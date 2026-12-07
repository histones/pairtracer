use super::*;
use crate::align::{self, status};
use flate2::{Compression, write::GzEncoder};
use serde_json::json;
use std::{collections::BTreeMap, fs::File, io::BufWriter};
fn membership(l: bool, r: bool) -> &'static str {
    match (l, r) {
        (true, true) => "both",
        (true, false) => "left_only",
        (false, true) => "right_only",
        _ => "neither",
    }
}
fn fraction(n: i64, d: i64) -> String {
    if d == 0 {
        "NA".into()
    } else {
        format!("{:.2}%", 100.0 * n as f64 / d as f64)
    }
}
pub fn run(a: Compare) -> Result<()> {
    ensure!(
        (0.0..=1.0).contains(&a.min_overlap) && a.mapq_threshold < 255,
        "invalid thresholds"
    );
    ensure!(!a.out_dir.exists(), "output already exists");
    let (m, rows) = prepare::load(&a.manifest, a.max_pairs)?;
    let l = align::load(&a.left_bam, 0, &rows, &m)?;
    let r = align::load(&a.right_bam, 1, &rows, &m)?;
    align::same_dict(&l, &r)?;
    fresh(&a.out_dir)?;
    let mut evidence = GzEncoder::new(
        BufWriter::new(File::create(a.out_dir.join("discordant_pairs.tsv.gz"))?),
        Compression::default(),
    );
    writeln!(
        evidence,
        "{}\tretention\tleft_status\tright_status\tlocation\tconfidence\tscore_tie\treasons\tanchor_shifts_bp\toverlap_fractions\tleft_mates_json\tright_mates_json",
        prepare::HEADER
    )?;
    let mut examples = BufWriter::new(File::create(a.out_dir.join("examples.tsv"))?);
    writeln!(examples, "category\tid")?;
    let mut example_counts = BTreeMap::new();
    let mut counts: BTreeMap<(String, String), i64> = BTreeMap::new();
    let mut add = |section: &str, k: &str| {
        *counts.entry((section.into(), k.into())).or_default() += 1;
    };
    let mut totals = [0i64; 2];
    for (i, row) in rows.iter().enumerate() {
        let lp = &l.pairs[i];
        let rp = &r.pairs[i];
        let (ls, rs) = (status(lp), status(rp));
        let keep = membership(row.branch[0].is_some(), row.branch[1].is_some());
        let proper = membership(ls == "proper", rs == "proper");
        totals[0] += i64::from(ls == "proper");
        totals[1] += i64::from(rs == "proper");
        add("retention", keep);
        add("whole_proper", proper);
        add("status_all", &format!("{ls}/{rs}"));
        if keep == "both" {
            add("joint_proper", proper);
            add("joint_status", &format!("{ls}/{rs}"))
        }
        let mut location = "NA";
        let mut confidence = "NA";
        let mut reasons = Vec::new();
        let mut shifts = [None; 2];
        let mut overlaps = [None; 2];
        let tie = lp
            .iter()
            .chain(rp)
            .flatten()
            .any(|m| m.mapped() && m.as_score.is_some() && m.as_score == m.xs);
        if proper == "both" {
            for (left, right) in lp.iter().flatten().zip(rp.iter().flatten()) {
                let same = left.contig == right.contig
                    && left.start0 == right.start0
                    && left.reverse == right.reverse;
                add("mate_start_strand", if same { "match" } else { "differ" });
            }
            let deltas =
                [0, 1].map(|j| align::delta(lp[j].as_ref().unwrap(), rp[j].as_ref().unwrap()));
            for (j, d) in deltas.iter().enumerate() {
                shifts[j] = d.shift;
                overlaps[j] = d.overlap;
                for reason in d.reasons(a.anchor_tolerance, a.min_overlap) {
                    reasons.push(format!("R{}_{reason}", j + 1))
                }
            }
            location = if deltas.iter().all(|d| d.exact) {
                "exact"
            } else if reasons.is_empty() {
                "changed_same_region"
            } else {
                "different"
            };
            confidence = if lp
                .iter()
                .chain(rp)
                .flatten()
                .all(|m| m.mapq != 255 && m.mapq >= a.mapq_threshold)
            {
                "high"
            } else {
                "low_or_unavailable"
            };
            add("location", location);
            add(confidence, location);
            if tie {
                add("score_tie", location)
            }
            for t in [0, 5, 10, 25] {
                if deltas
                    .iter()
                    .all(|d| d.reasons(t, a.min_overlap).is_empty())
                {
                    add("anchor_pass", &t.to_string());
                    if confidence == "high" {
                        add("high_anchor_pass", &t.to_string())
                    }
                }
            }
        }
        let category = format!("{keep}/{ls}/{rs}/{location}");
        let n = example_counts.entry(category.clone()).or_insert(0);
        if *n < 3 {
            writeln!(examples, "{category}\t{}", row.id)?;
            *n += 1
        }
        if keep != "both" || ls != rs || matches!(location, "changed_same_region" | "different") {
            writeln!(
                evidence,
                "{}\t{keep}\t{ls}\t{rs}\t{location}\t{confidence}\t{tie}\t{}\t{}\t{}\t{}\t{}",
                row.fields(i),
                if reasons.is_empty() {
                    category
                } else {
                    reasons.join(",")
                },
                serde_json::to_string(&shifts)?,
                serde_json::to_string(&overlaps)?,
                serde_json::to_string(lp)?,
                serde_json::to_string(rp)?
            )?
        }
    }
    evidence.finish()?.flush()?;
    examples.flush()?;
    let get = |s: &str, k: &str| *counts.get(&(s.into(), k.into())).unwrap_or(&0);
    let n = rows.len() as i64;
    let joint = get("retention", "both");
    let shared = get("joint_proper", "both");
    let locations = ["exact", "changed_same_region", "different"];
    let groups = ["both", "left_only", "right_only", "neither"];
    let sum = |s: &str, ks: &[&str]| ks.iter().map(|k| get(s, k)).sum::<i64>();
    let high = sum("high", &locations);
    ensure!(
        sum("retention", &groups) == n
            && sum("joint_proper", &groups) == joint
            && sum("location", &locations) == shared
            && totals[0] - totals[1]
                == get("whole_proper", "left_only") - get("whole_proper", "right_only"),
        "internal count reconciliation failed"
    );
    let mut t = BufWriter::new(File::create(a.out_dir.join("summary.tsv"))?);
    writeln!(
        t,
        "section\tcategory\tcount\tdenominator\tfraction\texcluded"
    )?;
    let mut line = |s: &str, k: &str, v: i64, d: i64, excluded: Option<i64>| -> Result<()> {
        writeln!(
            t,
            "{s}\t{k}\t{v}\t{d}\t{}\t{}",
            if d > 0 {
                format!("{:.8}", v as f64 / d as f64)
            } else {
                "NA".into()
            },
            excluded.map_or(".".into(), |x| x.to_string())
        )?;
        Ok(())
    };
    for (s, d) in [
        ("retention", n),
        ("whole_proper", n),
        ("joint_proper", joint),
    ] {
        for k in groups {
            line(s, k, get(s, k), d, None)?
        }
    }
    for (s, d) in [
        ("location", shared),
        ("high", high),
        ("low_or_unavailable", shared - high),
        ("score_tie", sum("score_tie", &locations)),
    ] {
        for k in locations {
            line(s, k, get(s, k), d, None)?
        }
    }
    for s in ["joint_status", "status_all"] {
        let statuses = [
            "proper",
            "two_mapped",
            "one_mapped",
            "neither_mapped",
            "not_submitted",
        ];
        for x in statuses {
            for y in statuses {
                if s == "joint_status" && [x, y].contains(&"not_submitted") {
                    continue;
                }
                let k = format!("{x}/{y}");
                line(
                    s,
                    &k,
                    get(s, &k),
                    if s == "joint_status" { joint } else { n },
                    None,
                )?
            }
        }
    }
    for s in ["anchor_pass", "high_anchor_pass"] {
        for k in ["0", "5", "10", "25"] {
            let v = get(s, k);
            line(
                s,
                k,
                v,
                if s == "anchor_pass" { shared } else { high },
                Some(shared - v),
            )?
        }
    }
    line("filter", "high_mapq", high, shared, Some(shared - high))?;
    for k in ["match", "differ"] {
        line(
            "mate_start_strand",
            k,
            get("mate_start_strand", k),
            2 * shared,
            None,
        )?;
    }
    line("whole", "left_proper", totals[0], n, None)?;
    line("whole", "right_proper", totals[1], n, None)?;
    line(
        "whole",
        "net_left_minus_right",
        totals[0] - totals[1],
        n,
        None,
    )?;
    let agree = shared - get("location", "different");
    line("location", "agree_including_exact", agree, shared, None)?;
    t.flush()?;
    let [left, right] = &m.labels;
    let sample = if a.synthetic {
        "Synthetic fixture. "
    } else {
        ""
    };
    let mut table = format!(
        "# Did the same original pairs map?\n\n{sample}Common raw prefix, {left} versus {right}. A proper placement requires both primary mates mapped and flagged proper.\n\n| Outcome | Pairs | Denominator | Percent |\n|---|---:|---:|---:|\n"
    );
    for (label, v, d) in [
        ("Retained by both".into(), joint, n),
        ("Proper in both".into(), shared, n),
        (
            format!("Only {left} proper among jointly retained"),
            get("joint_proper", "left_only"),
            joint,
        ),
        (
            format!("Only {right} proper among jointly retained"),
            get("joint_proper", "right_only"),
            joint,
        ),
        ("Exact placement".into(), get("location", "exact"), shared),
        (
            "Changed within same region".into(),
            get("location", "changed_same_region"),
            shared,
        ),
        (
            "Different reported region".into(),
            get("location", "different"),
            shared,
        ),
        ("Same region including exact".into(), agree, shared),
    ] {
        table.push_str(&format!("| {label} | {v} | {d} | {} |\n", fraction(v, d)))
    }
    table.push_str(&format!("\nBoth mates must pass the {} bp anchor and {:.1}% overlap cutoffs. Of {shared} shared proper pairs, {high} meet MAPQ {} on all four records. The whole-cohort proper counts are {} and {}, a signed difference of {}. Coordinates describe reported placements.\n",a.anchor_tolerance,100.*a.min_overlap,a.mapq_threshold,totals[0],totals[1],totals[0]-totals[1]));
    fs::write(a.out_dir.join("summary.md"), table)?;
    json(
        a.out_dir.join("run.json"),
        &json!({"pairtracer":env!("CARGO_PKG_VERSION"),"prepare":m,"alignment_inputs":[a.left_bam,a.right_bam],"verified_empty":[l.empty,r.empty],"program_headers":[l.pg,r.pg],"dictionary":[l.dict,r.dict],"argv":std::env::args().collect::<Vec<_>>(),"anchor_bp":a.anchor_tolerance,"overlap_fraction":a.min_overlap,"minimum_mapq":a.mapq_threshold,"denominator_nonzero":{"raw":n>0,"joint":joint>0,"shared_proper":shared>0,"high_mapq":high>0}}),
    )
}
