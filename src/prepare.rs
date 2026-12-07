use super::*;
use flate2::read::MultiGzDecoder;
use serde_json::json;
use std::{
    collections::HashMap,
    fs::File,
    io::{BufRead, BufReader, BufWriter},
};

pub const HEADER: &str = "id\traw_index1\traw_r1\traw_r2\tleft_present\tleft_r1\tleft_r2\tright_present\tright_r1\tright_r2";
pub struct Row {
    pub id: String,
    pub raw: [usize; 2],
    pub branch: [Option<[usize; 2]>; 2],
}
impl Row {
    pub fn fields(&self, i: usize) -> String {
        let mut s = format!("{}\t{}\t{}\t{}", self.id, i + 1, self.raw[0], self.raw[1]);
        for b in self.branch {
            match b {
                Some([x, y]) => s.push_str(&format!("\t1\t{x}\t{y}")),
                None => s.push_str("\t0\t.\t."),
            }
        }
        s
    }
}
type Record = [String; 4];
fn reader(path: &Path) -> Result<Box<dyn BufRead>> {
    let mut r = BufReader::new(File::open(path).with_context(|| path.display().to_string())?);
    if r.fill_buf()?.starts_with(&[31, 139]) {
        Ok(Box::new(BufReader::new(MultiGzDecoder::new(r))))
    } else {
        ensure!(
            !path
                .extension()
                .is_some_and(|e| e.eq_ignore_ascii_case("gz")),
            "missing gzip header: {}",
            path.display()
        );
        Ok(Box::new(r))
    }
}
fn read_record<'a>(
    r: &mut dyn BufRead,
    lines: &'a mut Record,
    mate: usize,
    mode: Mode,
) -> Result<Option<(&'a str, &'a Record)>> {
    for (i, line) in lines.iter_mut().enumerate() {
        line.clear();
        if r.read_line(line)? == 0 {
            ensure!(i == 0, "truncated FASTQ mate {mate}");
            return Ok(None);
        }
        while line.ends_with(['\r', '\n']) {
            line.pop();
        }
    }
    let mut tokens = lines[0]
        .strip_prefix('@')
        .context("missing @ header")?
        .split_ascii_whitespace();
    let id = normalize(tokens.next().context("empty header")?, mate, mode)?;
    if let Some(meta) = tokens.next()
        && (meta.starts_with("1:") || meta.starts_with("2:"))
    {
        ensure!(
            meta.as_bytes()[0] == b'0' + mate as u8,
            "mate metadata mismatch: {id}"
        );
    }
    ensure!(
        lines[2].starts_with('+')
            && !lines[1].is_empty()
            && lines[1].len() == lines[3].len()
            && lines[1].bytes().all(|b| b.is_ascii_graphic())
            && lines[3].bytes().all(|b| b.is_ascii_graphic()),
        "invalid FASTQ sequence/plus/quality for {id}"
    );
    Ok(Some((id, lines)))
}
fn scan(
    paths: [&Path; 2],
    mode: Mode,
    limit: usize,
    mut visit: impl FnMut(&str, [&Record; 2]) -> Result<()>,
) -> Result<usize> {
    let mut a = reader(paths[0])?;
    let mut b = reader(paths[1])?;
    let mut n = 0;
    let mut r1 = Record::default();
    let mut r2 = Record::default();
    while n < limit {
        match (
            read_record(&mut *a, &mut r1, 1, mode)?,
            read_record(&mut *b, &mut r2, 2, mode)?,
        ) {
            (None, None) => break,
            (Some((x, left)), Some((y, right))) => {
                ensure!(x == y, "mate mismatch {x} / {y}");
                visit(x, [left, right])?
            }
            _ => anyhow::bail!("unequal FASTQ lengths near pair {}", n + 1),
        }
        n += 1;
        if n % 1000000 == 0 {
            eprintln!("{}: scanned {n} pairs", paths[0].display());
        }
    }
    eprintln!("{}: read {n} pairs", paths[0].display());
    Ok(n)
}
#[derive(Serialize, Deserialize)]
pub struct Meta {
    pub labels: [String; 2],
    pub id_mode: Mode,
    pub selected: usize,
    pub retained: [usize; 2],
    pub complete_trim_scans: bool,
    pub manifest_sha256: String,
    pub provenance: serde_json::Value,
}
pub fn run(a: Prepare) -> Result<()> {
    ensure!(a.cohort_size <= a.max_pairs, "cohort exceeds limit");
    ensure!(
        a.left_label != a.right_label
            && [&a.left_label, &a.right_label].iter().all(|s| !s.is_empty()
                && s.bytes()
                    .all(|b| b.is_ascii_alphanumeric() || b == b'_' || b == b'-')),
        "labels must be distinct simple names"
    );
    fresh(&a.out_dir)?;
    let mut rows = Vec::new();
    let mut idx = HashMap::new();
    let paths = [
        [&a.raw_r1, &a.raw_r2],
        [&a.left_r1, &a.left_r2],
        [&a.right_r1, &a.right_r2],
    ];
    scan(
        paths[0].map(PathBuf::as_path),
        a.id_mode,
        a.cohort_size,
        |id, pair| {
            ensure!(
                idx.insert(id.to_owned(), rows.len()).is_none(),
                "duplicate raw ID {id}"
            );
            rows.push(Row {
                id: id.to_owned(),
                raw: pair.map(|r| r[1].len()),
                branch: [None, None],
            });
            Ok(())
        },
    )?;
    let mut scanned = [0; 2];
    let mut retained = [0; 2];
    for (b, side) in ["left", "right"].iter().enumerate() {
        let output =
            |m| File::create(a.out_dir.join(format!("{side}_R{m}.fq"))).map(BufWriter::new);
        let mut writers = [output(1)?, output(2)?];
        scanned[b] = scan(
            paths[b + 1].map(PathBuf::as_path),
            a.id_mode,
            usize::MAX,
            |id, pair| {
                if let Some(&i) = idx.get(id) {
                    ensure!(rows[i].branch[b].is_none(), "duplicate selected ID {id}");
                    rows[i].branch[b] = Some(pair.map(|r| r[1].len()));
                    retained[b] += 1;
                    for (rec, w) in pair.into_iter().zip(&mut writers) {
                        for line in rec {
                            writeln!(w, "{line}")?
                        }
                    }
                }
                Ok(())
            },
        )?;
        for w in &mut writers {
            w.flush()?
        }
    }
    let path = a.out_dir.join("cohort.tsv");
    {
        let mut f = BufWriter::new(File::create(&path)?);
        writeln!(f, "{HEADER}")?;
        for (i, r) in rows.iter().enumerate() {
            writeln!(f, "{}", r.fields(i))?
        }
        f.flush()?;
    }
    let mut files = Vec::new();
    for p in paths.into_iter().flatten() {
        let m = fs::metadata(p)?;
        files.push(json!({"path":p.canonicalize()?,"bytes":m.len(),"mtime_unix_s":m.modified()?.duration_since(std::time::UNIX_EPOCH)?.as_secs()}));
    }
    json(
        a.out_dir.join("prepare.json"),
        &Meta {
            labels: [a.left_label, a.right_label],
            id_mode: a.id_mode,
            selected: rows.len(),
            retained,
            complete_trim_scans: true,
            manifest_sha256: sha(&path)?,
            provenance: json!({"files_raw_left_right":files,"version":env!("CARGO_PKG_VERSION"),"argv":std::env::args().collect::<Vec<_>>(),"trim_pairs_scanned":scanned,"raw_pairs_read":rows.len(),"selection":"raw prefix"}),
        },
    )
}
pub fn load(path: &Path, max: usize) -> Result<(Meta, Vec<Row>)> {
    let m: Meta = serde_json::from_reader(File::open(path.with_file_name("prepare.json"))?)?;
    ensure!(
        m.complete_trim_scans && m.selected <= max && sha(path)? == m.manifest_sha256,
        "incomplete preparation, cohort exceeds limit, or manifest checksum differs"
    );
    let mut lines = BufReader::new(File::open(path)?).lines();
    ensure!(
        lines.next().transpose()?.as_deref() == Some(HEADER),
        "manifest header"
    );
    let mut rows = Vec::new();
    let mut counts = [0; 2];
    let mut ids = std::collections::HashSet::new();
    for line in lines {
        let l = line?;
        let f: Vec<_> = l.split('\t').collect();
        ensure!(
            rows.len() < max
                && f.len() == 10
                && f[1].parse::<usize>()? == rows.len() + 1
                && ids.insert(f[0].to_owned()),
            "invalid manifest row"
        );
        let mut branch = [None, None];
        for (b, k) in [4, 7].into_iter().enumerate() {
            match f[k] {
                "1" => {
                    branch[b] = Some([f[k + 1].parse()?, f[k + 2].parse()?]);
                    counts[b] += 1
                }
                "0" if f[k + 1] == "." && f[k + 2] == "." => (),
                _ => anyhow::bail!("bad presence"),
            }
        }
        rows.push(Row {
            id: f[0].into(),
            raw: [f[2].parse()?, f[3].parse()?],
            branch,
        })
    }
    ensure!(
        rows.len() == m.selected && counts == m.retained,
        "manifest totals differ"
    );
    Ok((m, rows))
}
