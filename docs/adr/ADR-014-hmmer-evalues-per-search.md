# ADR-014: Leave HMMER E-values per search; compare species on scores

- **Status**: Proposed
- **Date**: 2026-12-10
- **Deciders**: Jorge Gonzalez Garcia
- **Affects results**: no (as proposed); yes, slightly, under the alternative

## Context

HMMER is run once per query and species, on that species' selected hit sequences. An E-value
is a count of expected chance matches in the search, so it grows with the number of sequences
searched. The reporting cut-offs (`hmmer.evalue`, `hmmer.dom_evalue`, both 10 in the example) are
therefore slightly stricter for a species with more hits. A review of the code raised whether the
search size should be fixed (`hmmsearch -Z`, `--domZ`) so that the cut-offs mean the same for every
species.

## Evidence

The final run of the five model genomes (three PRDM9 queries; HMMER 3.4, Pfam 38.2), each of its
15 searches repeated with `-Z 100000 --domZ 100000`. Script and table: Workbench
`validation/hmmer_search_space.py`, `validation/out/hmmer_search_space.tsv`.

- The searches hold 6,428 to 19,385 sequences, a threefold range.
- Domains reported: 616,258 as it is, 588,526 with the fixed size (4.5% fewer).
- Every domain that differs is a zinc finger (PF00096) scoring 5.4 to 9.2 bits, below Pfam's
  gathering threshold for that profile. As it is, the weakest zinc finger kept scores 5.4 to 6.4
  bits depending on the species: the cut-offs differ by one bit across species.
- KRAB, SSXRD and SET: identical in every species (for example human 185, 8, 36).
- Domains above the gathering threshold: 501,710 both ways. `Above_GA` compares a bit score with a
  fixed threshold and does not depend on the search size.

## Decision

Change nothing in the search. Document that HMMER's E-value cut-offs apply per search, and that
`Score` and `Above_GA` are the measures to compare across species.

## Consequences

- Positive: no new setting, no arbitrary constant, results unchanged.
- Negative: at very permissive cut-offs, the weakest matches kept differ by about one bit between
  a species with few hits and one with many.
- Neutral: HMMER stays evidence, not a filter (ADR-010), so these weak matches decide nothing.

## Alternatives considered

- **A fixed search size in the config** (`-Z`): makes the cut-off uniform, but the value is
  arbitrary, changes 4.5% of the rows of the example (all weak, all sub-threshold), and adds a key
  to explain.
- **Score cut-offs instead of E-values**: uniform by construction, but `hmmer.min_score` and
  `use_gathering_threshold` already offer this to whoever wants it.

## Revisit trigger

A use of the HMMER table that depends on matches below the gathering threshold, or species whose
numbers of hits differ by orders of magnitude.

## References

- HMMER 3.4 User's Guide, "E-values" and the `-Z`, `--domZ` options.
