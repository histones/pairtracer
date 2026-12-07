use flate2::{Compression, read::MultiGzDecoder, write::GzEncoder};
use noodles::{bam, sam};
use sam::alignment::io::Write as _;
use std::{
    collections::{BTreeMap, BTreeSet},
    fs::{self, File},
    io::{Read, Write},
    path::{Path, PathBuf},
    process::Command,
};
use tempfile::TempDir;

#[test]
fn prefix_and_verified_end_of_trim_stream() {
    let d = Demo::new();
    d.prep(&["--cohort-size", "2"], true);
    let subset = d.read("inputs/right_R1.fq");
    let headers: Vec<_> = subset.lines().step_by(4).collect();
    assert_eq!(headers, ["@p02 1:N:0:demo", "@p01 1:N:0:demo"]);
    let d = Demo::new();
    let mut encoder = GzEncoder::new(Vec::new(), Compression::fast());
    encoder.write_all(d.read("right_R2.fq").as_bytes()).unwrap();
    let mut gzip = encoder.finish().unwrap();
    gzip.truncate(gzip.len() - 4);
    fs::write(d.path("right_R2.fq"), gzip).unwrap();
    d.prep(&["--cohort-size", "1"], false);
    assert!(!d.path("inputs/prepare.json").exists());
}

#[test]
fn suffix_collision_and_wrong_orientation() {
    for wrong in [true, false] {
        let d = Demo::new();
        for mate in [1, 2] {
            let path = format!("raw_R{mate}.fq");
            let suffix = if wrong { 3 - mate } else { mate };
            d.write(
                &path,
                &d.read(&path).replace("@p02 ", &format!("@p01/{suffix} ")),
            );
        }
        d.prep(&["--id-mode", "slash"], false);
    }
}
struct Demo {
    tmp: TempDir,
}
impl Demo {
    fn new() -> Self {
        let tmp = tempfile::tempdir().unwrap();
        for f in fs::read_dir("fixtures").unwrap() {
            let f = f.unwrap();
            fs::copy(f.path(), tmp.path().join(f.file_name())).unwrap();
        }
        Self { tmp }
    }
    fn path(&self, p: &str) -> PathBuf {
        self.tmp.path().join(p)
    }
    fn read(&self, p: &str) -> String {
        fs::read_to_string(self.path(p)).unwrap()
    }
    fn write(&self, p: &str, s: &str) {
        fs::write(self.path(p), s).unwrap()
    }
    fn call(&self, args: &[&str], ok: bool) -> String {
        let v = Command::new(env!("CARGO_BIN_EXE_pairtracer"))
            .current_dir(self.tmp.path())
            .args(args)
            .output()
            .unwrap();
        let err = String::from_utf8_lossy(&v.stderr);
        assert_eq!(v.status.success(), ok, "{args:?}: {err}");
        err.into()
    }
    fn prep(&self, extra: &[&str], ok: bool) {
        let mut args = vec![
            "prepare",
            "--out-dir",
            "inputs",
            "--raw-r1",
            "raw_R1.fq",
            "--raw-r2",
            "raw_R2.fq",
            "--left-r1",
            "left_R1.fq",
            "--left-r2",
            "left_R2.fq",
            "--right-r1",
            "right_R1.fq",
            "--right-r2",
            "right_R2.fq",
        ];
        args.extend_from_slice(extra);
        self.call(&args, ok);
    }
    fn cmp(&self, l: &str, r: &str, out: &str, ok: bool) -> String {
        self.call(
            &[
                "compare",
                "--manifest",
                "inputs/cohort.tsv",
                "--left-bam",
                l,
                "--right-bam",
                r,
                "--out-dir",
                out,
            ],
            ok,
        )
    }
}
fn bamify(src: &Path, out: &Path) {
    let mut r = sam::io::reader::Builder::default()
        .build_from_path(src)
        .unwrap();
    let h = r.read_header().unwrap();
    let mut w = bam::io::Writer::new(File::create(out).unwrap());
    w.write_header(&h).unwrap();
    for a in r.records() {
        w.write_alignment_record(&h, &a.unwrap()).unwrap()
    }
    w.try_finish().unwrap()
}
fn members(s: &str) -> BTreeSet<String> {
    let mut names = BTreeMap::new();
    for l in s.lines().filter(|l| !l.starts_with('@')) {
        let mut f = l.split('\t');
        let id = f.next().unwrap();
        let flag = f.next().unwrap().parse::<u16>().unwrap();
        if flag & (256 | 2048 | 4) == 0 && flag & 3 == 3 {
            *names.entry(id.to_owned()).or_insert(0) |= flag & 192
        }
    }
    names
        .into_iter()
        .filter(|(_, f)| *f == 192)
        .map(|(id, _)| id)
        .collect()
}
#[test]
fn golden_membership_bam_and_order() {
    let d = Demo::new();
    d.prep(&[], true);
    d.cmp("left.sam", "right.sam", "out", true);
    let s = d.read("out/summary.tsv");
    for (section, counts, keys, den) in [
        (
            "retention",
            vec![9, 1, 1, 1],
            vec!["both", "left_only", "right_only", "neither"],
            12,
        ),
        (
            "joint_proper",
            vec![6, 1, 1, 1],
            vec!["both", "left_only", "right_only", "neither"],
            9,
        ),
        (
            "whole_proper",
            vec![6, 2, 1, 3],
            vec!["both", "left_only", "right_only", "neither"],
            12,
        ),
        (
            "location",
            vec![1, 3, 2],
            vec!["exact", "changed_same_region", "different"],
            6,
        ),
        (
            "high",
            vec![1, 2, 1],
            vec!["exact", "changed_same_region", "different"],
            4,
        ),
        (
            "anchor_pass",
            vec![3, 3, 4, 4],
            vec!["0", "5", "10", "25"],
            6,
        ),
    ] {
        for (k, v) in keys.iter().zip(counts) {
            assert!(s.contains(&format!("{section}\t{k}\t{v}\t{den}\t")));
        }
    }
    let l = members(&d.read("left.sam"));
    let r = members(&d.read("right.sam"));
    assert_eq!(
        (
            l.len(),
            r.len(),
            l.intersection(&r).count(),
            l.difference(&r).count(),
            r.difference(&l).count()
        ),
        (8, 7, 6, 2, 1)
    );
    for b in ["left", "right"] {
        let src = d.read(&format!("{b}.sam"));
        let header = src.lines().filter(|x| x.starts_with('@'));
        let reverse = src.lines().rev().filter(|x| !x.starts_with('@'));
        d.write(
            "sorted.sam",
            &(header.chain(reverse).collect::<Vec<_>>().join("\n") + "\n"),
        );
        bamify(&d.path("sorted.sam"), &d.path(&format!("{b}.bam")));
    }
    d.cmp("left.bam", "right.bam", "bam", true);
    for f in [
        "summary.tsv",
        "summary.md",
        "examples.tsv",
        "discordant_pairs.tsv.gz",
    ] {
        assert_eq!(
            fs::read(d.path(&format!("out/{f}"))).unwrap(),
            fs::read(d.path(&format!("bam/{f}"))).unwrap()
        )
    }
    let mut evidence = String::new();
    MultiGzDecoder::new(File::open(d.path("out/discordant_pairs.tsv.gz")).unwrap())
        .read_to_string(&mut evidence)
        .unwrap();
    assert!(evidence.lines().any(|l| l.starts_with("p04\t")
        && l.contains("low_or_unavailable\ttrue")
        && l.contains("R1_contig")));
    assert!(s.contains("joint_status\tproper/one_mapped\t1"));
    assert!(s.contains("joint_status\ttwo_mapped/proper\t1"));
    assert!(s.contains("joint_status\tneither_mapped/neither_mapped\t1"));
    d.cmp("left.sam", "right.sam", "out", false);
    d.prep(&[], false);
}
#[test]
fn strict_failures() {
    let d = Demo::new();
    d.prep(&[], true);
    let s = d.read("left.sam");
    let line = s.lines().find(|l| l.starts_with("p07")).unwrap();
    for bad in [
        s.replacen(line, "", 1).replace("\n\n", "\n"),
        format!("{s}\n{line}\n").replace("\n\n", "\n"),
        s.replace("p07", "p11"),
        s.replace("p07", "stranger"),
        s.replace("LN:2000", "LN:2001"),
        s.replace("p07\t99", "p07\t67"),
        s.replace("p07\t99", "p07\t3"),
        s.replace("p07\t99", "p07\t98"),
    ] {
        d.write("bad.sam", &bad);
        d.cmp("bad.sam", "right.sam", "bad", false);
        assert!(!d.path("bad/summary.tsv").exists())
    }
    d.cmp("EMPTY", "right.sam", "bad", false);
    for (b, hash) in [("left.sam", "a"), ("right.sam", "b")] {
        d.write(
            b,
            &d.read(b)
                .replace("LN:2000", &format!("LN:2000\tM5:{}", hash.repeat(32))),
        );
    }
    d.cmp("left.sam", "right.sam", "bad", false);
}
#[test]
fn fastq_errors() {
    for kind in 0..9 {
        let d = Demo::new();
        let file = if kind == 0 { "raw_R1.fq" } else { "left_R1.fq" };
        let s = d.read(file);
        let bad = match kind {
            0 | 1 => {
                let mate = file.replace("R1", "R2");
                d.write(&mate, &d.read(&mate).replace("p02", "p01"));
                s.replace("p02", "p01")
            }
            2 => s.replace("p02", "other"),
            3 => s.lines().take(39).collect::<Vec<_>>().join("\n"),
            4 => s.replace("\n+\n", "\n-\n"),
            5 => s.replace("@p01", "p01"),
            6 => s.replace("1:N:", "2:N:"),
            7 => s.replacen("IIII", "I", 1),
            _ => s.lines().skip(4).collect::<Vec<_>>().join("\n"),
        };
        d.write(file, &bad);
        d.prep(&[], false);
        assert!(!d.path("inputs/prepare.json").exists());
    }
}
#[test]
fn empty_and_bounds() {
    let d = Demo::new();
    d.prep(&["--cohort-size", "0"], true);
    d.cmp("EMPTY", "EMPTY", "out", true);
    assert!(
        d.read("out/summary.tsv")
            .contains("location\texact\t0\t0\tNA")
    );
    let d = Demo::new();
    for m in [1, 2] {
        d.write(&format!("right_R{m}.fq"), "")
    }
    d.prep(&[], true);
    d.cmp("left.sam", "EMPTY", "out", true);
    let d = Demo::new();
    d.prep(&["--max-pairs", "1", "--cohort-size", "2"], false);
}
#[test]
fn concatenated_gzip_slash_headers() {
    let d = Demo::new();
    for side in ["raw", "left", "right"] {
        for mate in [1, 2] {
            let file = format!("{side}_R{mate}.fq");
            let s = d
                .read(&file)
                .replace(&format!(" {mate}:N"), &format!("/{mate} {mate}:N"));
            let mut compressed = Vec::new();
            let lines: Vec<_> = s.lines().collect();
            for chunk in lines.chunks(4) {
                let mut g = GzEncoder::new(&mut compressed, Compression::fast());
                writeln!(g, "{}", chunk.join("\n")).unwrap();
                g.finish().unwrap();
            }
            fs::write(d.path(&file), compressed).unwrap()
        }
    }
    d.prep(&["--id-mode", "slash"], true);
    assert!(d.read("inputs/left_R1.fq").contains("@p01/1 1:N"));
    d.cmp("left.sam", "right.sam", "out", true);
}
