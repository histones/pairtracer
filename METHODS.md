# Methods

## Picking the pairs

`prepare` takes the first N pairs from the raw FASTQs. If the file has fewer than N, you get what's there, and that count is the denominator. That's the top of the file, not a random sample, so lane or instrument order can bias them.

It then reads both sets of trimmed files all the way through, looking for those same pairs. This can take a while on full files, even when N is small. It prints progress every million pairs.

Both commands stop at 100,000 pairs by default to limit memory. To go higher, set `--max-pairs` on each of them.

### Input files

FASTQs can be plain or gzipped, with four lines per record. An empty plain file is fine.

Pairs are matched on the read name, meaning everything after the `@` up to the first space. If your names end in `/1` and `/2`, add `--id-mode slash`, otherwise `prepare` stops with an error. Duplicate names among the chosen pairs are also an error.

## Comparing the alignments

`compare` needs `cohort.tsv` and `prepare.json` in the same folder, plus a SAM or BAM for each run. The records can be in any order.

Align both runs to the same index with the same settings. `compare` checks that the reference names and lengths match, and the MD5s if both files have them. It can't check your aligner settings.

Keep unmapped reads in the output. Every pair that survived trimming needs one primary record per mate, mapped or not. If any are missing, `compare` lists up to 12 problems and stops before writing a report. If a run kept none of the pairs, pass `EMPTY` instead of a file.

Secondary and supplementary records are ignored. Reads marked as duplicates still count.

### What counts as proper

Both mates are mapped and the aligner flagged both as properly paired. Everything else is `two_mapped`, `one_mapped`, `neither_mapped` or `not_submitted` (the pair was gone before alignment).

### What counts as the same place

This only applies to pairs that are proper in both runs.

- `exact`: both mates have the same contig, strand, start, end and CIGAR.
- `changed_same_region`: not exact, but both mates have the same contig and strand, their 5′ ends are within 10 bp, and they overlap by at least 80% of the shorter alignment.
- `different`: at least one mate fails that check.

Change the cutoffs with `--anchor-tolerance` and `--min-overlap`. Only aligned bases (M, = and X) count toward overlap, so deletions and skipped regions don't. For a reverse-strand read, the 5′ end is its last aligned base.

A pair is `high` confidence if all four records have MAPQ 20 or more (`--mapq-threshold`). MAPQ 255 means unavailable, so it never counts as high. `score_tie` means at least one of the four has AS equal to XS, so the aligner found another spot that scored just as well. If those tags are missing, you can't tell.

Agreement only means the two runs put a pair in the same place. They can both be wrong.

## Output from `prepare`

| File | What's in it |
|---|---|
| `left_R1.fq`, `left_R2.fq`, `right_R1.fq`, `right_R2.fq` | The chosen pairs that survived each trim, ready to align |
| `cohort.tsv` | One row per raw pair: its position in the raw file, read lengths, and whether each trim kept it (0 or 1). A dot means absent. |
| `prepare.json` | Counts, settings, input paths, sizes and modification times, and a checksum for `cohort.tsv` |

## Output from `compare`

| File | What's in it |
|---|---|
| `summary.md` | The main results table |
| `summary.tsv` | Every count, with its denominator |
| `discordant_pairs.tsv.gz` | Details for each pair that differed between runs or was missing from either one |
| `examples.tsv` | Up to three read names for each kind of outcome |
| `run.json` | Settings, versions, reference details and aligner command lines, if the files have them |

`discordant_pairs.tsv.gz` and `examples.tsv` contain read names, so check before sharing them outside the lab.

`prepare.json` and `run.json` are written last. If one is missing, that run didn't finish. Use a new output folder each time, since neither command will overwrite an old one.

### `summary.tsv`

`fraction` is `count` divided by `denominator`, or NA if the denominator is zero. `excluded` is how many shared proper pairs a filter dropped, with a dot where that doesn't apply.

| Section | Counts | Out of |
|---|---|---|
| `retention` | Pairs kept by both trims, one, or neither | All raw pairs |
| `whole_proper` | Pairs proper in both runs, one, or neither | All raw pairs |
| `joint_proper` | The same split | Pairs kept by both trims |
| `status_all` | Left status / right status | All raw pairs |
| `joint_status` | Left status / right status | Pairs kept by both trims |
| `location` | Exact, same region or different. `agree_including_exact` adds the first two. | Pairs proper in both |
| `high`, `low_or_unavailable` | The location split by MAPQ | Pairs in that MAPQ group |
| `score_tie` | The location split for tied pairs | Tied pairs that are proper in both |
| `filter` | Pairs that pass the MAPQ cutoff | Pairs proper in both |
| `anchor_pass` | Same-region pairs when the 5′ cutoff is 0, 5, 10 or 25 bp | Pairs proper in both |
| `high_anchor_pass` | The same, for high-MAPQ pairs | High-MAPQ pairs proper in both |
| `mate_start_strand` | Single mates whose contig, start and strand all match, and those that differ | Mates of pairs proper in both |
| `whole` | Proper pairs in each run, and left minus right | All raw pairs |

### `discordant_pairs.tsv.gz`

Each row starts with the `cohort.tsv` columns, then gives the statuses, the location call and why a pair failed the region check. `anchor_shifts_bp` and `overlap_fractions` list R1 then R2, with null where there's nothing to compare, such as mates on different contigs.

The last two columns hold each run's alignments as JSON. `sam_pos1` is the 1-based position from the file. `start0` and `end0_exclusive` are 0-based, and null for unmapped reads.

## Checks

```sh
cargo fmt --check
cargo clippy --all-targets -- -D warnings
cargo test --locked
```

As a cross-check, Picard CompareSAMs 3.5.0 on the six fixture pairs that are proper in both runs gave 6 matching mates and 6 that differ, the same as `mate_start_strand`.

That isn't the same question as the location calls. In p02, one mate gets shorter but starts in the same place. Picard calls that mate a match, while `pairtracer` calls the pair `changed_same_region`.

If you just want to compare two alignment files, try [Picard CompareSAMs](https://gatk.broadinstitute.org/hc/en-us/articles/4414586790555-CompareSAMs-Picard) or [BamUtil diff](https://genome.sph.umich.edu/wiki/BamUtil%3A_diff).
