# Synthetic fixture ledger

Written before implementing the comparator. The six placement examples have both mates mapped properly on both branches. Positions below use SAM's one-based POS. Default settings are 10 bp, 80% overlap and MAPQ 20.

| Raw ID | Auto | BGI | Expected observation |
|---|---|---|---|
| p01 | proper | proper | Exact, high MAPQ |
| p02 | proper | proper | Forward 3′ shortening, unchanged anchor, high MAPQ |
| p03 | proper | proper | Reverse 3′ shortening, POS increases 4, last covered base stays fixed, high MAPQ |
| p04 | proper | proper | Pair switches contig, MAPQ 255, equal AS and XS on one BGI mate |
| p05 | proper | proper | Pair moves 100 bp on the same contig, high MAPQ |
| p06 | proper | proper | R1 shifts 6 bp over a 40 bp footprint, 85% overlap, MAPQ 10 |
| p07 | proper | one mapped | BGI R2 carries mapped mate coordinates |
| p08 | two mapped | proper | Auto discordant |
| p09 | neither mapped | neither mapped | Both submitted |
| p10 | proper | absent | Auto alone retained |
| p11 | absent | one mapped | BGI alone retained |
| p12 | absent | absent | Lost before alignment |

Of 12 originals, retention is 9 both, 1 auto only, 1 BGI only and 1 neither. Among 9 jointly retained the proper-pair table is 6 both, 1 auto only, 1 BGI only and 1 neither. Across all 12 the branches place 8 and 7 properly, with 2 auto-only and 1 BGI-only. Net auto advantage is 1.

Among 6 proper in both, 1 is exact, 3 changed within region and 2 materially different. Same region including exact is 4/6. Among 4 high-MAPQ pairs the bins are 1, 2 and 1. The two low/unavailable pairs split 0, 1 and 1. With overlap held at 80%, agreement at anchor tolerances 0, 5, 10 and 25 is 3, 3, 4 and 4 of 6. Shared proper placements account for 6/12 originals.
