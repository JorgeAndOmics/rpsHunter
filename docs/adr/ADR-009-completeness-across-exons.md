# ADR-009: Completeness measured per locus across exons, not from per-hit flags

- **Status**: Accepted (2026-11-27)
- **Date**: 2026-11-26
- **Deciders**: Jorge Gonzalez Garcia
- **Affects results**: yes

## Context

`rpsbproc` flags a call incomplete (N, C or NC) when 20% or more of the model is missing at an end.
The pipeline reports these flags as domain completeness: "Complete", "Truncated", "Bitruncated" in
the tile plot, the completeness bars and the contingency table. Each call comes from one tBLASTn
hit, and a hit covers one exon.

## Evidence

Measured on the five model genomes (three PRDM9 queries; CDD 3.22, Pfam 38.2, BLAST 2.17.0) against a
truth set built from RefSeq annotation of human, mouse and *Desmodus rotundus*: Pfam gathering
thresholds on the annotated proteins, mapped through exons to genome coordinates.

Every domain below is complete in the annotated protein, so a flag can only come from how the genome
was searched. Share of matching calls flagged incomplete (subset E <= 1e-3):

| True domain | Human | Mouse | *Desmodus* |
|---|---|---|---|
| SET (always split across exons) | 100% of 27 | 100% of 24 | 100% of 69 |
| Zinc finger split across exons | 99.5% of 364 | 98.9% of 372 | 99.2% of 477 |
| Zinc finger in one exon | 51.1% of 4,399 | 50.3% of 4,611 | 57.0% of 4,089 |
| KRAB split across exons | 12.4% of 129 | 29.4% of 109 | 2.6% of 78 |
| KRAB in one exon | 0% of 4 | 0% of 8 | 0% of 3 |

Adding the PRDM9-specific SET model (cd19193, absent today because its name starts with "PR-SET")
does not help in real genomes: SET stays a superfamily-level call in all five, because no single
exon covers enough of the model. On the intronless toy gene the same model gives a specific hit.

## Decision

Stop presenting the per-hit flag as truncation. For each locus and model, combine the calls from its
exons in model coordinates (RPS-BLAST reports the aligned model positions) and report the fraction
of the model covered; "complete" means covered beyond a threshold (default 80%, matching the flag's
own definition). The per-hit flag stays in the per-hit table under its own name.

## Consequences

- Positive: a multi-exon domain can be recognised as complete; completeness figures describe
  biology instead of intron positions.
- Negative: a new aggregation step; coverage across exons can be inflated when two paralogous
  fragments fall in one locus (limited by ADR-008).
- Neutral: the three completeness figures are redrawn from the new measure (figures milestone).

## Amendment (proposed 2026-12-10): model equivalents

**Status of the amendment:** Proposed. The decider asked for the column on 2026-12-10; the
definition below awaits approval before it is merged.

**Context.** `Copies` is the largest number of separate places one model occurs at. For a repeat
family that is the size of the array. For a domain split across exons each exon piece is a place:
one SET domain in three exons reads 3, the same as three tandem copies of a one-exon domain.

**Decision.** Add `Model_Equivalents` beside `Copies`. For the family's best model (the one
`Coverage` refers to), each separate place contributes the fraction of the model it covers, and the
contributions are added up. Calls that overlap on a strand are one place, so a piece found through
several hits or queries counts once. `Copies`, `Coverage` and every other column are unchanged.

**Evidence** (final run of the model genomes, loci rebuilt with the column; every other value of
`locus_families` is identical, 4,412 rows):

| Locus | Family | Copies | Model equivalents |
|---|---|---|---|
| Human PRDM9 | SET (three exons) | 3 | 1.02 |
| Human PRDM7 | SET | 3 | 1.02 |
| Mouse Prdm9 | SET | 3 | 1.02 |
| *Desmodus*, the locus holding four annotated genes | SET | 17 | 4.97 |
| same | SSXRD | 5 | 4.81 |

Of the 28 loci where SET has 3 or 4 places, all read 1 model equivalent. Over the loci carrying
SSXRD and SET, the SET equivalents add up to 2.0 in human (PRDM9, PRDM7), 1.0 in mouse, and 26.8
over the 21 loci of *Desmodus*, where `Copies` adds up to 83.

**Limits.** The number refers to one model. For a repeat family whose best model spans several
repeat units (a multi-finger model, for example), it counts that model's worth, not repeat units;
`Copies` remains the measure of an array. A value near 1 does not say the pieces belong to one
gene, only that together they amount to one domain.

## Alternatives considered

- **Spliced protein-to-genome alignment** (miniprot, exonerate) before the domain search: gives whole
  proteins and would make flags meaningful, but replaces the search stage; a larger change, noted
  for the backlog.
- **Keep the flags and warn**: leaves the main figures misleading.

## Revisit trigger

The search stage produces spliced gene models.

## References

- Workbench `validation/out/incomplete_*.txt`; NCBI rpsbproc README.
