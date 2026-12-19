# Why 89 singleton histories do not contradict 88 truth-table orbits

Combine [the four-update certificate for 143 full singleton histories](https://github.com/eliottcassidy2000/math/blob/a2e895e68bb2e611fde6ff5d260f57e790608b68/research/elementary-rules-singleton-143-orbits-four-update-certificate.md) with [the exact frontier eligibility test](https://github.com/eliottcassidy2000/math/blob/f982b4e39759fb7db1d554dd50b1a127a422d83f/research/hardy-all-elementary-rules-singleton-frontier-eligibility.md). Grouping by the first five public rows is valid because the former certificate proves no later split. Each group then has fixed background and frontier eligibility: these depend on its full history.

| Background | No full-speed edge | Left only | Right only | Both | Reflection-fixed |
| --- | ---: | ---: | ---: | ---: | ---: |
| Remains 0 | 2 | 9 | 9 | 17 | 11 |
| Settles at 1 | 27 | 12 | 12 | 3 | 12 |
| Alternates | 26 | 11 | 11 | 4 | 12 |
| Totals | 55 | 32 | 32 | 24 | 35 |

After reflection there are **37** no-full-speed-edge classes, **32** one-sided classes and **20** two-sided classes, adding to **89**. Counts in this table are public histories, not truth tables, and no fixed-center conclusion follows from their frontier types.

## Two complementary public probes recover the 88-orbit model

Run one update of each of the two complementary singleton seeds: a one on the zero background and a zero on the one background. Record the three cells at −1,0,+1 and the outside background of both resulting rows. The input neighborhoods for the first probe are exactly 000,001,010,100, and for the second they are exactly 111,110,101,011. These are disjoint and exhaust the eight available truth-table entries. Thus the two observed rows recover the full named truth table, with no need for further updates. This is a test of public elementary rules on eight explicit local inputs.

Reflection swaps the outer positions in both rows. Color conjugacy swaps the probes and complements their outputs. These operations are equivariant on the paired observation, unlike the color swap on the one-seed census. Of the 256 paired observations, 64 are fixed by reflection (six input orbits), 16 by color conjugacy (four complementary input pairs), and 16 by their combination (four input pairs, since the center bit flips). Burnside then gives (256+64+16+16)/4=**88**. The one-seed 89 and two-seed 88 count different objects.

A reflection-fixed singleton history always has a reflection-symmetric representative: its set of visited neighborhoods is reflection-invariant, the outputs there respect reflection, and one can choose reflection-invariant values freely off that set. The two notions of fixed object therefore differ through unused truth-table entries, not through a missing symmetry in the dynamics.

The 89 also echoes [the 89 syndromes per centroid in the binary Golay archive](https://github.com/eliottcassidy2000/math/blob/ef97edb36fe4fdcfe857256dae322f7df02e5dd5/05-knowledge/results/euler_golay_89_coboundary_and_two_canonical_55_34_splits_20261212.md): one is a reflection quotient, the other 2047/23 by translation. The common count alone is not an identification.
