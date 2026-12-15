# Four-step rail: wider local-order obstructions

The [two-step Helly bound](https://github.com/eliottcassidy2000/math/blob/2753bd2dde7412df2860ae54d2484df68ea64fa0/research/fermat-width-two-rail-exact-helly-number.md) is b+1. Four minority steps permit at least **b+3** for every b≥5. This is a local common-order obstruction, not an integer-square rail.

## Eight-site seed on the 4-by-5 grid

The blocked heights in columns 0 through 4 are respectively {5}, {2,4}, {1,4}, {1,3}, {0}. The sets reachable after taking any number of upward steps in each successive column are {0,1,2,3,4}, {0,1,3}, {0,3}, {0}, empty. Thus no order survives.

A path is specified by the four heights of its rightward moves. Here is one private witness for each blocker; each listed path meets exactly that blocker.

| Site | Rightward heights |
|---|---|
| (4,0) | 0,0,0,0 |
| (3,1) | 0,0,0,1 |
| (2,1) | 0,0,2,2 |
| (1,2) | 0,2,2,2 |
| (3,3) | 3,3,3,3 |
| (2,4) | 3,3,4,4 |
| (1,4) | 3,5,5,5 |
| (0,5) | 5,5,5,5 |

## Stretching a row

Duplicate height 3 into a band of b−4 consecutive rows, each with only the column-3 blocker, and shift the two original higher rows upward. A path avoiding the new cut would project to a path avoiding the seed by collapsing the band, so the expanded set is a cut. For each old blocker off the band, lift its private path by inserting all new upward moves at its column when it crosses the band. The seed path avoids (3,3), so this creates no new hit. Each blocker in the band has a private path running up column 0 to its own height, across that row, and then up column 4; neither outside blocker lies on that path. The total is 7+(b−4)=b+3.

As in the [fixed-rectangle square-mask construction](https://github.com/eliottcassidy2000/math/blob/18ff66a316a36fcf26ebcbe31c7ebbf18ff4f3ff/research/heraclitus_mixed_rail_all_orderings_square_density_20261215.md), choose one sufficiently large good prime per blocker and prescribe that precisely its blocker fails locally. CRT puts the charts on one launch parameter, independent of any fixed coprime launch modulus. Each chart is necessary, but this establishes only local incompatibility of the orders.

## Exact small census

Exhaustive minimal hitting sets for all monotone paths give:

| grid | number of inclusion-minimal cuts | largest size |
|---|---:|---:|
| 3×3 | 65 | 4 |
| 3×4 | 159 | 5 |
| 3×5 | 344 | 6 |
| 3×6 | 693 | 7 |
| 3×7 | 1344 | 8 |
| 4×4 | 521 | 6 |
| 4×5 | 1500 | 8 |
| 4×6 | 4079 | 9 |
| 4×7 | 10888 | 10 |
| 5×5 | 5601 | 10 |

The seed construction is sharp in the three verified four-step rectangles starting at b=5; larger widths and an all-b upper bound remain open here. To replay: start with the singleton family containing the empty mask. For each path mask, keep every current hitting set it already meets; otherwise adjoin each path site separately, then discard duplicates and all strict supersets. The family after each iteration is exactly the set of minimal transversals of the paths processed so far.

The broader [marked-compatibility dictionary](https://github.com/eliottcassidy2000/abstract-structures/blob/ee404caaa977558f20eddf6c1a7199802fadbf12/abstract-concepts/marked-sign-packet-sieve-and-four-tile-gluing.md) explains why aggregate compatibility is weaker: the property here is a single common word, not a CRT sign or an unmarked phase.
