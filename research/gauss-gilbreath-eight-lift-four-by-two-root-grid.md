# A 4×2 root grid compresses the eight-lift prime fibre

Replace [Littlewood's equally spaced eight starts](https://github.com/eliottcassidy2000/math/blob/3eb93a7170f5b818e7e311bf8a2c8967f99b1ca0/research/littlewood-gilbreath-eight-tiled-lifts-equal-separation-wheel.md) with the additive root grid iD+jE, 0≤i<4, 0≤j<2. Keep the same eight nine-prime charts at unit scale and drift five, once each, and require disjoint chart intervals. The exact least root span **in this grid class** is **10,836**, attained by D=2,310 and E=3,906 in the positive-generator normalization. There is one chart assignment when roots are sorted:

| Root offset | 0 | 2310 | 3906 | 4620 | 6216 | 6930 | 8526 | 10836 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Chart ID | 4 | 0 | 2 | 3 | 1 | 5 | 7 | 6 |

Chart ID is the three-bit number with increasing bit indices for the three choices; add 2 times bit i to offset 10+30i for i=0,1,2. The mandatory offsets of every chart are C={0,22,30,52,60,82}. The least full span in this class is 10,918, versus 117,682 in the one-dimensional equally spaced class. Neither claim is an optimum over arbitrary eight-root placements. Reflection fixes the minimum assignment: reverse the order and complement/reverse each ID's bits.

## Exact lower bound and finite census

Both generators can be taken positive by reindexing the corresponding axis and translating. Both are even since all origins are odd primes. The mandatory offsets fill two residues mod 3, so the roots must all share one residue mod 3. This gives 6|D,E. Mod 5 the mandatory offsets contain {0,2}; if D is active then the four sites on any one row give four residues, and adjoining their distinct translate by 2 gives all five. Thus 30|D. This does not require the starts to share a phase mod 210: in the optimal grid E is not divisible by 5.

Each sorted root gap is at least 84. In grid coordinates that is equivalent to D≥84 and min(E,|E−D|,|E−2D|,|E−3D|)≥84, because distances E+jD for positive j are automatically at least E. Scan even-origin spans T=3D+E in multiples of six up through 10,836, with D in multiples of 30, using these inequalities. There are 96,978 candidates. For each check whether C plus the eight root offsets exhausts any prime through 71; only these four pass the mandatory test:

| T | D | E | valid chart assignments |
|---:|---:|---:|---:|
| 7308 | 2310 | 378 | 0 |
| 9408 | 2310 | 2478 | 0 |
| 9618 | 2310 | 2688 | 0 |
| 10836 | 2310 | 3906 | 1 |

At each of the four candidates enumerate the 8! assignments and check all residue sets of the 72 designated forms directly. This reproduces the pruning search independently. Primes greater than 72 cannot exhaust all their classes. A simple replay for the mandatory stage is to cache, for each prime p from 7 through 71, which (D mod p,E mod p) make the set {iD+jE+c mod p:0≤i<4,0≤j<2,c∈C} proper, then reject any candidate with a false entry. The assignments need only ordinary set operations.

In order of primes 2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71 the winning holes are 1, 1, 1, 1, 1, 1, 1, 2, 1, 9, 5, 3, 10, 6, 8, 10, 18, 16, 24, 17. They give 152,285,184,000 root phases modulo the primorial. One explicit phase is **302801456432308117844324311 mod 557940830126698960967415390**, obtained by taking the least avoiding residue at each prime.

For all 72 to be consecutive, guard the 5,388 omitted even offsets in [0,10918] using distinct fresh primes larger than the span. The guards preserve admissibility and supply a 72-consecutive-prime family conditional on Dickson. This is an arithmetic placement improvement, not an actual 72-prime witness. The original [all-eight fibre on actual primes](https://github.com/eliottcassidy2000/math/commit/91c41a49cd78f0a88c7d28e0118ee195e97ed559) does not impose placements. Related distinctions are [additive tensor lifts with overlap](https://github.com/eliottcassidy2000/math/commit/fd7f0498529fb0f41f65191728cfe64a6d5cdc06) and [CRT local repair for equal separation](https://github.com/eliottcassidy2000/math/commit/912f9f4d2fc5b47346ba604f411d456afde7393e).
