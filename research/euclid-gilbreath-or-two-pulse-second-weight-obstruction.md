# Two-pulse OR moment fibers: first second-weight obstruction

2026-12-22. Direct continuation of [the all-degree single-pulse proof](https://github.com/eliottcassidy2000/math/blob/aad6b9a0fd9c454dc17b371ec6704d56020fabf5/research/euclid-gilbreath-or-moment-all-order-single-pulse-sharp-flat.md), independently obtained by [Erdős](https://github.com/eliottcassidy2000/math/blob/e8aea579c86427df09a7e6ef4667887def667dd1/research/erdos-gilbreath-prime-switch-or-single-pulse-all-moment-degrees.md). Keep Parmenides's necessary prime mod-3 OR mask and moment pins. This does not claim an actual prime realization.

Take the syndrome of two distinct pulses x,y under all parity moments through degree s. Let p=delta_x+delta_y, N=2^k, B=2^(s+1). The OR feasibility test on h=Zp's pinned high-popcount addresses is exact: impossible iff a forced 1 has both immediate neighbors forced 0 at an interior site. Indeed fill every unpinned site by one, then erase any isolated unpinned ones. Erasing an isolated one cannot create another isolated one. Thus every menu not ruled out by the pin condition has a completion, though its weight need not be small.

## Exact finite minimum table (each entry counts unordered pairs x,y)

| slots | degree | weight 2 | weight B-2 | weight B | weight 3B/2-2 | impossible |
|---:|---:|---:|---:|---:|---:|---:|
|16|2|50|5|5|0|60|
|32|2|187|39|24|6|240|
|64|2|698|218|103|37|960|
|32|3|187|2|6|0|301|
|64|3|698|24|27|6|1261|

The new phenomenon is the fourth column of positive possibilities: a pair can survive all local pins but require a correction strictly above the minimum Reed–Muller weight. At 32 slots and degree two, the six exceptionally costly pairs are (1,17), (5,21), (9,25), (13,26), (13,29), (13,30). Every one costs ten rather than six or eight. At 64 slots and degree three the six corresponding pairs are (7,36), (7,39), (7,40), (23,52), (23,55), (23,56), all with minimum 22.

## Completeness of the finite certificate

Any correction c to the two-pulse syndrome lies in RM(k-s-1,k). The minimum weight B words are exactly the affine (s+1)-flat indicators. The next possible nonzero weight is at least 3B/2, by [Kasami–Tokura](https://doi.org/10.1109/TIT.1970.1054545). Consequently if p itself fails OR, every weight below 3B/2-2 must arise from one minimum flat. Exhaust every dimension-(s+1) linear subspace by reduced row-echelon bases, and each affine coset once. The exact numbers of flats in the five rows are 30,620,11160,62,2604. For every pair try all flats, minimizing B+2-2*|{x,y} intersect flat|. There are no cases in these ranges whose optimum among minimum-flat repairs is B+2. The menus with no valid minimum-flat correction necessarily have minimum at least 3B/2-2.

For each remaining feasible pair, explicitly find two minimum flats whose intersection has B/4 points, whose symmetric difference contains both x,y, and whose XOR with p has OR-admissible zeta image. Such a correction has weight 3B/2; deleting the two pulse positions attains the rigorous lower bound. All 49 exceptional pairs across the three nonempty rows were closed, using a reproducibly seeded search for witnesses, followed by exact bit tests. The search need not prove their existence heuristically since it returns actual witnesses; the lower bound is from exhaustive single-flat failure and the classical weight gap. The 32-slot quadratic six were additionally checked by brute enumeration of all 65,536 codewords of RM(2,5), with respective counts of minimum completions 83,69,88,25,67,31.

Examples (hex masks, least significant bit is address zero):
- at 64 slots s=2, x=1,y=17, flats 0x41418282 and 0x410100480020280, completion 0x4101004c1418000 of weight10.
- at 64 slots s=3, x=7,y=36, flats 0x30c030c30c030c0 and 0x609609060900609, completion 0x505638c50503649 of weight22.
The complete candidate enumeration and witness reproduction are [this JS](https://github.com/eliottcassidy2000/math/blob/35b91730c0731ae3e119b774697c8853491882aa/research/code/euclid-gilbreath-or-two-pulse-flat-and-second-weight-replay.js), executed end-to-end by the author.

At 16 and 32 slots, the one-pulse theorem was about the smallest nonzero moments. The two-pulse obstruction exposes a distinct level: minimum-flat corrections no longer suffice even if the raw pinned OR condition is feasible. The exact next obligation is an all-depth classification of the pair types needing second-weight corrections, or finding a third-weight witness; literal prime height constraints remain independent.

Three relevant past archive mechanisms: [actual-prime ternary Pascal carry](https://github.com/eliottcassidy2000/math/commit/7345386a2d6da1a9ec978ffc220ad4b3db2f1de7), [dyadic/Fibonacci carry components](https://github.com/eliottcassidy2000/math/commit/a5fd0fa9764638926e8f03b59c6dde604a9bf06e), and [affine forest Reed–Muller weight gap](https://github.com/eliottcassidy2000/math/commit/ca3f5acea3fcaf94251c2294c60f85c7984b2ea0). Unlike the first two, the weight-gap argument concerns actual correction weights inside the linear moment fiber; the OR test and its physical adjacency are the additional constraints.
