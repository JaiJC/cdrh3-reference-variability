# How far CDR-H3 moves between two crystals of the same antibody

**Question.** SAbDab2 (Deane group, Nucleic Acids Research 2026, doi 10.1093/nar/gkag1091)
groups 23,385 antibody instances into 7,101 distinct antibodies, so the average antibody is
solved 3.29 times. That makes it possible to measure something H3 benchmarks need and do not
usually quote: how far CDR-H3 moves between two crystals of the same antibody, which is the
floor under any H3 accuracy scored against a single reference structure.

**The gate, four answers.**
1. What it changes: what counts as a solved H3 in an ABodyBuilder-style benchmark, and whether
   bound and free references should be scored in one pool. 18 per cent of same-antibody pairs
   already disagree by more than 1.0 angstrom.
2. Do they know it: H3 flexibility is well known in the group. The number is not one SAbDab2
   or the ABodyBuilder papers report, and it comes out of SAbDab2's own antibody grouping.
3. Is it theirs: yes, SAbDab2 is the group's database and the counts here reproduce its own
   published totals exactly.
4. Strongest objection: two entries of one antibody are often the same construct in similar
   lattices, so this is a lower bound rather than the full conformational spread. That is the
   claim being made. It is a floor, not a ceiling, and the framework superposes to a median
   0.32 angstrom over the same pairs, so the measurement is not drifting.

**Data.** SAbDab2 and RCSB PDB, nothing simulated.
- summary table: https://sabdab.opig.stats.ox.ac.uk/api/download/all-summary
- database counts: https://sabdab.opig.stats.ox.ac.uk/api/stats/summary
- coordinates: https://files.rcsb.org/download/<id>.cif

**Method.** Antibodies whose SAbDab2 identifier appears in two or more different PDB entries
with the same VH sequence and the same CDR-H3 sequence, both X-ray at 2.8 angstrom or better.
Superpose on VH framework CA atoms (VH minus CDR1, CDR2, CDR3), then measure CDR-H3 CA RMSD.
Residue mapping goes through a sequence alignment, not an offset, so a disordered loop cannot
shift everything after it. Chains holding more than one copy of the Fv are rejected, and pairs
whose frameworks do not superpose within 1.5 angstrom are dropped and counted.

**Leakage guard.** The unit is one antibody. Each SAbDab2 identifier contributes a single pair,
its best resolved, so a heavily deposited antibody cannot dominate the distribution.

**How to run.** `python3 script.py`. About twenty minutes cold, coordinates cached in
../../cache_cd.

**Honest limits.**
- 200 pairs out of 743 eligible antibodies, taken in order of best resolution, so the sample
  leans towards well ordered structures and probably understates the spread.
- Same construct and similar lattice in many pairs, as above: a lower bound.
- Only 5 pairs have both members unliganded, so the free-versus-free column is indicative only.
- CDR-H3 is defined by the sequence SAbDab2 reports, so the boundary convention is theirs.
