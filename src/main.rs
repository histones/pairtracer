mod align;
mod prepare;
mod report;

use anyhow::{Context, Result, ensure};
use clap::{Args, Parser, Subcommand, ValueEnum};
use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};
use std::{
    fs,
    io::{Read, Write},
    path::{Path, PathBuf},
};

#[derive(Parser)]
#[command(
    version,
    about = "Compare paired placements in a common original read cohort"
)]
struct Cli {
    #[command(subcommand)]
    command: Command,
}
#[derive(Subcommand)]
enum Command {
    Prepare(Prepare),
    Compare(Compare),
}
#[derive(Clone, Copy, ValueEnum, Serialize, Deserialize, PartialEq)]
enum Mode {
    Literal,
    Slash,
}
#[derive(Args)]
struct Prepare {
    #[arg(long)]
    raw_r1: PathBuf,
    #[arg(long)]
    raw_r2: PathBuf,
    #[arg(long)]
    left_r1: PathBuf,
    #[arg(long)]
    left_r2: PathBuf,
    #[arg(long)]
    right_r1: PathBuf,
    #[arg(long)]
    right_r2: PathBuf,
    #[arg(long, default_value = "auto")]
    left_label: String,
    #[arg(long, default_value = "bgi")]
    right_label: String,
    #[arg(long, default_value_t = 100000)]
    cohort_size: usize,
    #[arg(long, default_value_t = 100000)]
    max_pairs: usize,
    #[arg(long, value_enum, default_value = "literal")]
    id_mode: Mode,
    #[arg(long)]
    out_dir: PathBuf,
}
#[derive(Args)]
struct Compare {
    /// Identify a synthetic demonstration in the reader-facing report.
    #[arg(long)]
    synthetic: bool,
    #[arg(long)]
    manifest: PathBuf,
    #[arg(long)]
    left_bam: String,
    #[arg(long)]
    right_bam: String,
    #[arg(long, default_value_t = 10)]
    anchor_tolerance: u64,
    #[arg(long, default_value_t = 0.8)]
    min_overlap: f64,
    #[arg(long, default_value_t = 20)]
    mapq_threshold: u8,
    #[arg(long, default_value_t = 100000)]
    max_pairs: usize,
    #[arg(long)]
    out_dir: PathBuf,
}
fn normalize(token: &str, mate: usize, mode: Mode) -> Result<&str> {
    let mut id = token;
    for (suffix, n) in [("/1", 1), ("/2", 2)] {
        if let Some(base) = token.strip_suffix(suffix) {
            ensure!(
                matches!(mode, Mode::Slash),
                "terminal {suffix} requires --id-mode slash: {token}"
            );
            ensure!(n == mate, "mate suffix mismatch: {token}");
            id = base;
        }
    }
    ensure!(
        !id.is_empty()
            && id != "*"
            && id.len() <= 254
            && id.bytes().all(|c| (33..=126).contains(&c) && c != b'@'),
        "invalid QNAME: {id}"
    );
    Ok(id)
}
fn sha(path: &Path) -> Result<String> {
    let mut f = fs::File::open(path)?;
    let mut h = Sha256::new();
    let mut buf = [0; 65536];
    loop {
        let n = f.read(&mut buf)?;
        if n == 0 {
            break;
        }
        h.update(&buf[..n]);
    }
    Ok(format!("{:x}", h.finalize()))
}
fn json(path: PathBuf, v: &impl Serialize) -> Result<()> {
    let pending = path.with_extension("partial");
    let mut f = fs::File::create(&pending)?;
    serde_json::to_writer_pretty(&mut f, v)?;
    f.flush()?;
    drop(f);
    fs::rename(pending, path)?;
    Ok(())
}
fn fresh(p: &Path) -> Result<()> {
    fs::create_dir(p)
        .with_context(|| format!("creating fresh output directory {}", p.display()))?;
    Ok(())
}
fn main() -> Result<()> {
    match Cli::parse().command {
        Command::Prepare(a) => prepare::run(a),
        Command::Compare(a) => report::run(a),
    }
}
