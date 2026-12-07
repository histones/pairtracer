# pairtrace

Did two trimming runs map the same original read pairs? `pairtrace` follows each pair from raw FASTQ through trimming and alignment. It reports which pairs survived, which mapped properly, and whether both mates landed in the same region.

| Synthetic demo | Pairs |
|---|---:|
| Retained by both branches | 9 of 12 original pairs |
| Properly mapped by both | 6 of 9 jointly retained |
| Proper in only one branch | 1 auto only, 1 BGI only |
| Same reported region | 4 of 6 shared proper pairs |
| Placement detail | 1 exact, 3 changed within region, 2 different |

## Try it

Install stable Rust and run these commands from the repository root. The demo uses the included synthetic FASTQ and SAM files. Use fresh output directories each time.

**Windows PowerShell**

```powershell
.\demo.ps1 -OutDir demo-run
```

**Linux or macOS**

```sh
cargo build --release --locked
p=./target/release/pairtrace
"$p" prepare --raw-r1 fixtures/raw_R1.fq --raw-r2 fixtures/raw_R2.fq \
  --left-r1 fixtures/left_R1.fq --left-r2 fixtures/left_R2.fq \
  --right-r1 fixtures/right_R1.fq --right-r2 fixtures/right_R2.fq \
  --cohort-size 12 --out-dir demo-inputs
"$p" compare --synthetic --manifest demo-inputs/cohort.tsv \
  --left-bam fixtures/left.sam --right-bam fixtures/right.sam --out-dir demo-results
cat demo-results/summary.md
```

## How it works

1. **Prepare.** Select the first N pairs from the raw files. Store their names in a hash map. Scan each trimmed FASTQ pair to the end, recording which names survived and writing the matching reads to paired subsets.
2. **Align.** Map each subset with the same reference, aligner and settings. Save both primary mate records, including unmapped mates. The demo supplies this step's output. The [Rivanna pilot](rivanna-pilot.sh) shows a Bowtie2 and samtools pipeline.
3. **Compare.** Join each primary SAM or BAM record to its original pair by name and mate number. A retained pair missing a primary mate stops the comparison. Among pairs flagged proper in both branches, the default region rule requires **each mate** to match contig and strand, shift its aligned 5′ end by at most 10 bp and cover at least 80% of the smaller aligned footprint in common.

For example, shortening the 3′ end of a reverse-strand read can move its SAM start while leaving its 5′ end fixed. That pair can change alignment details and still count toward region agreement.

## Find your way around

| File | Start here for |
|---|---|
| [prepare.rs](src/prepare.rs) | Paired FASTQ validation, read IDs, cohort and subset files |
| [align.rs](src/align.rs) | Primary mate records, SAM flags and CIGAR overlap |
| [report.rs](src/report.rs) | Paired counts, denominators and output tables |
| [Fixture ledger](fixtures/EXPECTED.md) | Expected answers for all 12 demo pairs |
| [Methods and file formats](METHODS.md) | ID normalization, confidence, empty branches and evidence columns |

Run `cargo test --locked` to check the fixture, BAM/SAM agreement and failure cases. Use `pairtrace prepare --help` and `pairtrace compare --help` for CLI options after building.

[MIT license](LICENSE)
