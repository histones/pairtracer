# pairtracer

Checks whether the same read pairs map after two different trims, and whether they land in the same place. Two runs can map the same number of pairs without mapping the same ones, so it goes by read name.

On 12 made-up pairs:

| What happened | Pairs |
|---|---:|
| Survived both trims | 9 of 12 |
| Mapped properly in both runs | 6 of those 9 |
| Mapped properly in just one run | 1 auto only, 1 BGI only |
| Landed in the same region in both runs | 4 of those 6 |

Of those 6, one matched exactly, three moved slightly and two landed somewhere else. All 12 are listed in [EXPECTED.md](fixtures/EXPECTED.md).

## Run the demo

You need stable Rust. The alignments are included, so you don't need Bowtie2. Run it from the repo root, and use a new output folder each time.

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

1. `prepare` takes the first N raw pairs and finds them in both sets of trimmed files. It writes a FASTQ pair for each trim.
2. You align both to the same index with the same settings, keeping unmapped reads. [rivanna-pilot.sh](rivanna-pilot.sh) does all three steps with Bowtie2 on Rivanna.
3. `compare` matches the alignments by read name. Mates count as the same region if they share a contig and strand, their 5′ ends are within 10 bp, and they overlap by at least 80% of the shorter one. Both mates have to pass.

See [METHODS.md](METHODS.md) for the details and output columns. Run the tests with `cargo test --locked`.

[MIT license](LICENSE)
