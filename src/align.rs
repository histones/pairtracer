use super::*;
use crate::prepare::{Meta, Row};
use noodles::{bam, sam};
use sam::alignment::Record;
use std::{
    collections::{BTreeMap, HashMap},
    fs::File,
    io::{BufRead, BufReader, Seek, SeekFrom},
};
pub type Dict = BTreeMap<String, (u64, Option<String>)>;

#[derive(Serialize)]
pub struct Mate {
    pub flag: u16,
    pub contig: String,
    pub sam_pos1: u64,
    pub start0: Option<u64>,
    pub end0_exclusive: Option<u64>,
    pub reverse: bool,
    pub cigar: String,
    pub mapq: u8,
    pub as_score: Option<i64>,
    pub xs: Option<i64>,
    pub nm: Option<i64>,
    #[serde(skip)]
    pub blocks: Vec<(u64, u64)>,
}
impl Mate {
    pub fn mapped(&self) -> bool {
        self.flag & 4 == 0
    }
    pub fn proper(&self) -> bool {
        self.flag & 2 != 0
    }
    pub fn anchor(&self) -> u64 {
        if self.reverse {
            self.blocks.last().unwrap().1 - 1
        } else {
            self.blocks[0].0
        }
    }
}
pub type Pair = [Option<Mate>; 2];
pub struct Branch {
    pub pairs: Vec<Pair>,
    pub dict: Dict,
    pub pg: Vec<String>,
    pub empty: bool,
}
pub fn footprint(cigar: &str, start: u64) -> Result<(u64, Vec<(u64, u64)>)> {
    let mut n = 0u64;
    let mut pos = start;
    let mut blocks = Vec::new();
    let mut operations = Vec::new();
    for b in cigar.bytes() {
        if b.is_ascii_digit() {
            n = n
                .checked_mul(10)
                .and_then(|v| v.checked_add((b - b'0') as u64))
                .context("CIGAR overflow")?;
            continue;
        }
        ensure!(n > 0, "bad CIGAR {cigar}");
        operations.push(b);
        match b {
            b'M' | b'=' | b'X' | b'D' | b'N' => {
                let end = pos.checked_add(n).context("position overflow")?;
                if matches!(b, b'M' | b'=' | b'X') {
                    blocks.push((pos, end));
                }
                pos = end
            }
            b'I' | b'S' | b'H' | b'P' => (),
            _ => anyhow::bail!("invalid CIGAR {cigar}"),
        }
        n = 0;
    }
    ensure!(
        n == 0 && !blocks.is_empty(),
        "malformed or empty footprint {cigar}"
    );
    let mut interior = operations.as_slice();
    interior = interior.strip_prefix(b"H").unwrap_or(interior);
    interior = interior.strip_suffix(b"H").unwrap_or(interior);
    interior = interior.strip_prefix(b"S").unwrap_or(interior);
    interior = interior.strip_suffix(b"S").unwrap_or(interior);
    ensure!(
        !interior.iter().any(|c| matches!(c, b'H' | b'S')),
        "internal clipping in {cigar}"
    );
    Ok((pos, blocks))
}
fn parse(record: &dyn Record, flag: u16, header: &sam::Header) -> Result<Mate> {
    let reference = record.reference_sequence(header).transpose()?;
    let contig = match reference {
        Some((name, _)) => std::str::from_utf8(name.as_ref())?,
        None => "*",
    };
    let pos = record
        .alignment_start()
        .transpose()?
        .map_or(0, |p| usize::from(p) as u64);
    let mut buf = Vec::new();
    sam::io::writer::record::write_cigar(&mut buf, &record.cigar())?;
    let cigar = String::from_utf8(buf)?;
    let (start, end, blocks) = if flag & 4 == 0 {
        ensure!(pos > 0, "mapped POS=0");
        let (_, reference) = reference.context("missing mapped reference")?;
        let (end, blocks) = footprint(&cigar, pos - 1)?;
        ensure!(
            end <= reference.length().get() as u64,
            "alignment exceeds contig"
        );
        (Some(pos - 1), Some(end), blocks)
    } else {
        (None, None, vec![])
    };
    let (mut as_score, mut xs, mut nm) = (None, None, None);
    for field in record.data().iter() {
        let (tag, value) = field?;
        let slot = match tag.as_ref() {
            b"AS" => &mut as_score,
            b"XS" => &mut xs,
            b"NM" => &mut nm,
            _ => continue,
        };
        ensure!(slot.is_none(), "duplicate score or edit-distance tag");
        *slot = Some(value.as_int().context("expected integer tag")?);
    }
    Ok(Mate {
        flag,
        contig: contig.into(),
        sam_pos1: pos,
        start0: start,
        end0_exclusive: end,
        reverse: flag & 16 != 0,
        cigar,
        mapq: record.mapping_quality().transpose()?.map_or(255, u8::from),
        as_score,
        xs,
        nm,
        blocks,
    })
}
fn stream<R>(
    mut reader: impl sam::alignment::io::Read<R>,
    mut visit: impl FnMut(&sam::Header, &dyn Record),
) -> Result<sam::Header> {
    let header = reader.read_alignment_header()?;
    for record in reader.alignment_records(&header) {
        visit(&header, &*record?);
    }
    Ok(header)
}
pub fn status(p: &Pair) -> &'static str {
    match p {
        [Some(x), Some(y)] => match (x.mapped(), y.mapped()) {
            (true, true) if x.proper() => "proper",
            (true, true) => "two_mapped",
            (false, false) => "neither_mapped",
            _ => "one_mapped",
        },
        _ => "not_submitted",
    }
}
pub fn load(path: &str, b: usize, rows: &[Row], m: &Meta) -> Result<Branch> {
    let mut branch = Branch {
        pairs: (0..rows.len()).map(|_| [None, None]).collect(),
        dict: Dict::new(),
        pg: vec![],
        empty: path == "EMPTY",
    };
    if branch.empty {
        ensure!(
            m.retained[b] == 0,
            "EMPTY requires verified zero retained pairs"
        );
        return Ok(branch);
    }
    let idx: HashMap<_, _> = rows
        .iter()
        .enumerate()
        .map(|(i, r)| (r.id.as_str(), i))
        .collect();
    let mut errors = 0;
    let mut samples = vec![];
    let mut issue = |msg: String| {
        errors += 1;
        if samples.len() < 12 {
            samples.push(msg)
        }
    };
    let mut consume = |header: &sam::Header, record: &dyn Record| -> Result<()> {
        let flag = record.flags()?.bits();
        if flag & 0x900 != 0 {
            return Ok(());
        }
        let mate = match flag & 0xc0 {
            64 => 1,
            128 => 2,
            _ => anyhow::bail!("invalid mate bits"),
        };
        ensure!(flag & 1 != 0, "unpaired primary");
        let name = record.name().context("missing QNAME")?;
        let id = normalize(std::str::from_utf8(name.as_ref())?, mate, m.id_mode)?;
        let &i = idx.get(id).context("ID outside cohort")?;
        ensure!(rows[i].branch[b].is_some(), "ID absent from branch");
        let slot = &mut branch.pairs[i][mate - 1];
        ensure!(slot.is_none(), "duplicate primary mate {mate}");
        *slot = Some(parse(record, flag, header)?);
        Ok(())
    };
    let visit = |header: &sam::Header, record: &dyn Record| {
        if let Err(e) = consume(header, record) {
            issue(format!(
                "{}: {e:#}",
                record.name().unwrap_or_else(|| "?".as_bytes().into())
            ))
        }
    };
    let mut file = BufReader::new(File::open(path)?);
    let header = if file.fill_buf()?.starts_with(&[31, 139]) {
        const EOF_BLOCK: [u8; 28] = [
            31, 139, 8, 4, 0, 0, 0, 0, 0, 255, 6, 0, 66, 67, 2, 0, 27, 0, 3, 0, 0, 0, 0, 0, 0, 0,
            0, 0,
        ];
        file.seek(SeekFrom::End(-28))?;
        let mut tail = [0; 28];
        file.read_exact(&mut tail)?;
        ensure!(tail == EOF_BLOCK, "missing BGZF EOF marker in {path}");
        file.rewind()?;
        stream(bam::io::Reader::new(file), visit)?
    } else {
        stream(sam::io::Reader::new(file), visit)?
    };
    use sam::header::record::value::map::reference_sequence::tag::MD5_CHECKSUM;
    for (name, reference) in header.reference_sequences() {
        let digest = reference
            .other_fields()
            .get(&MD5_CHECKSUM)
            .map(|v| v.to_string().to_ascii_lowercase());
        branch
            .dict
            .insert(name.to_string(), (reference.length().get() as u64, digest));
    }
    let mut writer = sam::io::Writer::new(Vec::new());
    writer.write_header(&header)?;
    branch.pg = std::str::from_utf8(writer.get_ref())?
        .lines()
        .filter(|l| l.starts_with("@PG\t"))
        .map(str::to_owned)
        .collect();
    ensure!(!branch.dict.is_empty(), "missing reference dictionary");
    for (i, p) in branch.pairs.iter().enumerate() {
        if rows[i].branch[b].is_none() {
            continue;
        }
        if let [Some(x), Some(y)] = p {
            if x.proper() != y.proper()
                || x.proper() && !(x.mapped() && y.mapped())
                || [(x, y), (y, x)].iter().any(|(a, b)| {
                    ((a.flag & 8 == 0) != b.mapped())
                        || (b.mapped() && (a.flag & 32 != 0) != b.reverse)
                })
            {
                issue(format!("{}: inconsistent mate flags", rows[i].id))
            }
        } else {
            issue(format!("{}: missing primary mate(s)", rows[i].id))
        }
    }
    ensure!(
        errors == 0,
        "{errors} input inconsistencies in {path}: {}",
        samples.join(", ")
    );
    Ok(branch)
}
pub fn same_dict(a: &Branch, b: &Branch) -> Result<()> {
    if a.empty || b.empty {
        return Ok(());
    }
    ensure!(
        a.dict.len() == b.dict.len(),
        "reference dictionary size differs"
    );
    for (k, (len, md)) in &a.dict {
        let (l, d) = b.dict.get(k).context("reference dictionary names differ")?;
        ensure!(
            l == len && !matches!((md,d),(Some(x),Some(y)) if x!=y),
            "reference dictionary differs for {k}"
        )
    }
    Ok(())
}
pub struct Delta {
    pub shift: Option<u64>,
    pub overlap: Option<f64>,
    pub strand: bool,
    pub exact: bool,
}
impl Delta {
    pub fn reasons(&self, t: u64, o: f64) -> Vec<&'static str> {
        let mut v = vec![];
        if self.shift.is_none() {
            v.push("contig")
        }
        if !self.strand {
            v.push("strand")
        }
        if self.shift.is_some_and(|s| s > t) {
            v.push("anchor")
        }
        if self.overlap.is_some_and(|x| x < o) {
            v.push("overlap")
        }
        v
    }
}
pub fn delta(a: &Mate, b: &Mate) -> Delta {
    let same = a.contig == b.contig;
    let mut covered = 0;
    let (mut i, mut j) = (0, 0);
    while same && i < a.blocks.len() && j < b.blocks.len() {
        let (x, y) = a.blocks[i];
        let (z, w) = b.blocks[j];
        covered += y.min(w).saturating_sub(x.max(z));
        if y <= w { i += 1 } else { j += 1 }
    }
    let size = |m: &Mate| m.blocks.iter().map(|(x, y)| y - x).sum::<u64>();
    Delta {
        shift: same.then(|| a.anchor().abs_diff(b.anchor())),
        overlap: same.then(|| covered as f64 / size(a).min(size(b)) as f64),
        strand: a.reverse == b.reverse,
        exact: same
            && a.reverse == b.reverse
            && a.start0 == b.start0
            && a.end0_exclusive == b.end0_exclusive
            && a.cigar == b.cigar,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn covered_blocks_and_anchor() {
        let make = |cigar: &str, flag: u16| {
            let input =
                format!("@SQ\tSN:ref\tLN:1000\nx\t{flag}\tref\t101\t20\t{cigar}\t*\t0\t0\t*\t*\n");
            let mut reader = sam::io::Reader::new(input.as_bytes());
            let header = reader.read_header().unwrap();
            let record = reader.records().next().unwrap().unwrap();
            parse(&record, flag, &header).unwrap()
        };
        let a = make("2H3S2D5=2I3X5N2M1P2D1S1H", 16);
        assert_eq!(a.blocks, [(102, 107), (107, 110), (115, 117)]);
        assert_eq!(a.anchor(), 116);
        let b = make("10M", 16);
        let d = delta(&a, &b);
        assert_eq!(d.shift, Some(7));
        assert_eq!(d.overlap, Some(0.8));
        assert!(d.reasons(7, 0.8).is_empty());
        assert_eq!(delta(&b, &make("10M", 0)).reasons(10, 0.8), ["strand"]);
        for bad in ["0M", "10D", "10M2", "3M2S1M", "2M1H2M", "10Q"] {
            assert!(footprint(bad, 100).is_err());
        }
    }
}
