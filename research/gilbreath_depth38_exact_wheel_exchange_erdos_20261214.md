# Depth 38: exact exchange graph for sparse hot gap wheels

**FINITE-EXACT.** Use the [sparse-hot depth convention](https://github.com/eliottcassidy2000/math/commit/5e701b0065ba15aa941be643e3864193dca92290). A literal word contains 39 raw digits (prime half-gaps minus 1), all at most H, at most two at least 4. The window has 40 offsets including zero. Call the word hot at the apex if 38 iterations of adjacent absolute difference give a value at least 2. A wheel is a set of primes; it rules out a word if some tested prime is exhausted by its offsets. Multiplying all offsets by 2 does not affect exhaustion for odd primes, and physical offsets never exhaust 2.

At H=8, the wheel suffices **exactly** if it includes M={3,5,7,23} and at least two of {11,13,17}. At H=9 the same criterion applies, together with the clause **11 or 19**. In particular 11 and 13 are not individually indispensable; 17 can replace either but not both. Raising the digit cap from 8 to 9 removes precisely the minimal wheel that omits 11 and 19, and repairs it by adjoining 19.

## Necessity: edges are literal, not inferred from one missed test

Each witness exhausts exactly the primes in its row; the only possible odd primes are at most 37. All witnesses except the starred row also fit H=8.

| Full exhaustion set | Literal witness |
|---|---|
| 13, 17 | `313210123213123210132122232101202108402` |
| 23 | `010132122322212021087012310123222123101` |
| 11, 17 | `212322132120123210132107801321012321021` |
| 11, 19 * | `321232120123210132197013212223221232101` |
| 3 | `000301103213114400030330303313022203033` |
| 11, 13 | `321021232101321312322120210750123212232` |
| 7 | `012021012322212021201322212021024322812` |
| 5 | `202122013132131202212223131013104021802` |

## Sufficiency: enumerate only minimal transversals

From the [wheel-color card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-rootless-wheel-colors.md), keep gaps and a mark, not just a color count. Here the mark is the **entire exhaustion set**; deleting the mark would turn a disjunction into a misleading claim that each tested prime is necessary. As in the [size-change register](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/rooted-size-change/README.md), the exact continuation information matters. At H=8 the nontrivial clauses are the edges of a triangle and at H=9 one pendant edge is added. Sufficient wheels are vertex covers after the singleton coordinates have been forced in.

| H | Minimal wheel, excluding M | Visits through the bad-parent search | Surviving bad depth-38 words |
|---|---|---:|---:|
| 8 | 11, 13 | 634019 | 0 |
| 8 | 11, 17 | 711259 | 0 |
| 8 | 13, 17 | 915697 | 0 |
| 9 | 11, 13 | 1129515 | 0 |
| 9 | 11, 17 | 1274575 | 0 |
| 9 | 13, 17, 19 | 1793641 | 0 |

[Standalone replay](https://github.com/eliottcassidy2000/math/blob/64339b292596d78c8e6c7d6a1e41b7d0d112b0f6/04-computation/gilbreath_depth38_wheel_transversals_erdos_20261214.js): use Node.js to verify all witnesses, generate the minimal transversals directly, and enumerate the surviving bad cones for those wheels. The certificate search uses the published canonical bad-parent construction: if both parents are binary a child is binary; prefer the left prefix when it is bad; otherwise the right suffix is uniquely eligible. Each qualifying residue set remains qualifying on any subinterval; hence pruning cannot hide a witness. Independent shallow seeds precede the ownership rule. No amount of prime testing can repair a failed clause, because the listed witness passes every prime outside it.

For actual consecutive primes **starting above 23**, the theorem gives binary apices for windows satisfying the gap budget (each tested prime is smaller than the starting prime, so no offset residue equal to the negative start can occur). Any deeper actual-prime cone with nonbinary apex contains a depth-38 bad ancestor and hence in that ancestor at least three gaps of size at least 10, or some gap exceeding 18 at H=8 / 20 at H=9. There is no global bound on these exceptions, or on the prime-2 anchored edge. This does not prove Gilbreath.
