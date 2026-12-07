# pairtracer

Did the same read pairs map after both trims? Two runs can map the same number of pairs and still disagree on which ones mapped. `pairtracer` checks the original read names. When both runs place a pair properly, it checks where each mate landed.

Here's what that looks like on 12 synthetic pairs.

| What happened | Pairs |
|---|---:|
| Survived both trims | 9 of 12 |
| Mapped properly in both runs | 6 of those 9 |
| Mapped properly in just one run | 1 auto only, 1 BGI only |
| Landed in the same region in both runs | 4 of those 6 |

Of the six shared proper pairs, one matched exactly. Three had small changes at the same locus. The other two landed in different regions. You can check each call against the [12 fixture pairs](fixtures/EXPECTED.md).

## Run the demo

From the repo root, use stable Rust and a fresh output directory. The fixture includes the alignments, so you can try it without Bowtie2.

**Windows PowerShell**

```powershell
.\demo.ps1 -OutDir demo-run
```

**Linux or macOS**

```sh
cargo build --release --locked
p=./target/release/pairtracer
"$p" prepare --raw-r1 fixtures/raw_R1.fq --raw-r2 fixtures/raw_R2.fq \
  --left-r1 fixtures/left_R1.fq --left-r2 fixtures/left_R2.fq \
  --right-r1 fixtures/right_R1.fq --right-r2 fixtures/right_R2.fq \
  --cohort-size 12 --out-dir demo-inputs
"$p" compare --synthetic --manifest demo-inputs/cohort.tsv \
  --left-bam fixtures/left.sam --right-bam fixtures/right.sam --out-dir demo-results
cat demo-results/summary.md
```

## How it works

`prepare` takes the first N pairs from the raw FASTQs and looks up their names in both sets of trimmed files. It writes a list of the original pairs and a pair of FASTQs for each trim. To compare your own runs, align those subsets against the same index with the same settings. Keep the unmapped records too. The [Rivanna script](rivanna-pilot.sh) shows the Bowtie2 commands.

`compare` matches primary SAM or BAM records by read name and mate number. If a retained pair is missing a mate record, it stops. When both runs flag a pair as proper, each mate has to pass the region check. By default, its contig and strand must match, its aligned 5′ end can move up to 10 bp, and the two alignments must overlap across at least 80% of the smaller covered footprint.

The 5′ end matters for reverse-strand reads. Trimming four bases off the 3′ end can move the SAM start by four bases while the 5′ end stays put. The demo's third pair does exactly that.

Run `cargo test --locked` for the fixture and input checks. The [methods](METHODS.md) cover read names, cutoffs and output columns. For the Rust itself, start with [prepare.rs](src/prepare.rs), then [align.rs](src/align.rs) and [report.rs](src/report.rs).

[MIT license](LICENSE)
