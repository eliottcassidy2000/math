# Time-fourteen Rule 30 witnesses at gaps 27 and 37

2026-12-11. Continuing [Shannon's periodic rim certificates](shannon_rule30_periodic_rim_obstructions_7_15_25_31_20261211.md) and [Gauss's through-time-13 union](https://github.com/eliottcassidy2000/math/commit/b1e585861a04e3b32af9b076f3acb3cf4357884a), the least time period is **14** at both gaps 27 and 37. The witnesses supply all positive gaps in the seven residue classes

    0, +/-27, +/-28, +/-37 (mod 92).

This is one new period-14 family, not the full union of all period-14 obstructions.

Use 14-bit temporal column words with bit 0 at time zero. From a pair (C,R) at spatial sites (0,1) iterate left by (ror_14(C) XOR (C OR R), C). The two choices per gap are:

| Gap | First phase | Second phase | Spatial periods |
|---|---|---|---|
| 27 | (14835, 11938) | (14835, 4445) | 644 and 644 |
| 37 | (7353, 5929) | (7353, 5294) | 644 and 644 |

In the gap-27 pair the exact matching columns in the forward spatial direction are 0,27,64 modulo 92; all 14 time phases already disagree at site 1. In the gap-37 pair the matching columns are 0,37,65 modulo 92; the first discrepancy sites at times 0,...,13 are 1,1,1,3,3,2,2,1,1,1,3,3,2,2. Either matching-position set has the same difference residues modulo 92. In the gap-27 pair for each of the seven residues, use the least positive representative and an aligned start with both endpoints in the matching set: the OR of the interior XOR column words equals 16383, so a discrepancy exists at every tick. Increasing a gap by 92 keeps its ending probe matched and retains the original discrepant interior.

## Minimum time and replay method

Exhaustively ran the backward functional graph for periods 1 through 14. At a fixed period each cyclic state is one phase of a bi-infinite periodic tape; taking all cycles covers every possible spatial period. Group cycle phases by their observed endpoints at the desired gap, and compare each interior with one representative in its group. If any two interiors differ, at least one differs from the representative. Periods 1 through 13 had no differing interiors at gaps 27 and 37; in particular none could differ at every tick. At period 14 the explicit pairs above have full-time disagreement.

At time 13 the graph has 6 directed cycles and 1,472 cyclic states. At time 14 it has 18 cycles and 4,378 cyclic states. The last two replays examined 4^13+4^14=335,544,320 states. To fit the period-14 census in 64 MiB, use two bits per state: mark an unvisited orbit gray until it reaches gray/black; if gray, extract the cycle, then walk again from the start to turn its gray states black. A black state never becomes gray. This reproduces the same directed cycles as a 32-bit start-ID table without storing a path.

The certificates concern periodic boards, and finite-seed ambiguity for arbitrarily long time by the usual backward-cone truncation. They do not prove non-synchronization at every unspecified gap or obstruct the extra parity probe.
