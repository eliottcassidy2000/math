# The joint quartic bank stays optimal at every fixed fault budget

The [noiseless joint bank](https://github.com/eliottcassidy2000/math/blob/f8be010974c96c599750edd093048e8f66f2c432/research/gilbreath-quartic-eight-intercept-joint-legality-sharp-wait.md) certifies legality and the maximum **arbitrary-start** wait of the 81 maximal quartic markings with eight intercepts. The [minimal-conflict supports](https://github.com/eliottcassidy2000/math/blob/80c7bbc6f028db6b8b3d19e1c1ef822a0f5e17e8/research/heraclitus_quartic_alias_switch_minimal_intercept_fault_bank.md) and [strongest-request temporal decomposition](https://github.com/eliottcassidy2000/math/blob/12943cf54f1fd6716a1aae2690823476bcb298d0/research/heraclitus_quartic_alias_temporal_eight_phase_max_law.md) make the joint calculation factor into four small identical counting problems.

Fix k=2t+s+1≤15. Require robust legality under t wrong yes/no bits and s visible erasures; also require the chosen phase bank to contain a witness to every sharp temporal horizon when its exact gap values are inspected. The temporal objective here is **presence of a correct maximizing witness**, not fault tolerance of that second readout. The joint fixed optimum is still **8k** distinct effective phases. The number of such effective phase banks is
```
F(k)^3 · (F(k)−G(k)),
F(k) = C(15,k)(C(15,k)−C(9,k)) − C(11,k)(C(11,k)−C(5,k)),
G(k) = C(11,k)(C(11,k)−C(9,k)−C(7,k)+C(5,k)).
```
Use zero for an out-of-range binomial. Upgrading each chosen effective phase to one full CRT representative multiplies by (7^{8k}). At k=1 this gives 331,776 effective banks, or 1,912,622,616,576 full banks, agreeing with the noiseless census. At k=3 (one wrong bit) it gives 393,708,111,784,615,330,000 effective banks. The smallest possible largest representative for k=1,…,15 is respectively
`349,349,544,649,739,934,964,1129,1324,1519,1624,1714,1909,2104,2134`.

## Why the count factors

An optimum robust legality bank must select exactly k effective phases from each of the eight disjoint private owner supports. Pair those supports by the four opposite-request coordinates, in order of the positive requests 60,62,66,68. Call the two private supports L and R in each pair. A temporal phase is labelled by which single address's worst wait it witnesses. By the temporal decomposition the label also witnesses every setting for which that address is strongest. An exact CRT intersection gives:

| private support | positive label | negative label | neither |
|---|---:|---:|---:|
| L | 0 | 4 | 11 |
| R | 6 | 4 | 5 |

No owner support sees a label from another pair. On the pair with positive address 66, the no-request horizon is witnessed in all four L negative-label phases and exactly four of the six R positive-label phases; no other phase within the eight owner supports witnesses the empty setting. Each intersection is a full seven-element fiber under reduction mod 2,145.

Each pair must select a positive label in R and a negative label somewhere. First count both choices under the positive condition; subtract the case where neither bank selects a negative. This is F. To omit the empty witness in the distinguished pair, L must select from its 11 nonnegative phases, while R must choose both among its two remaining positive labels and among its four negative labels, with five neutral phases available. Inclusion–exclusion is G. All four pairs independent gives the formula.

For the bottleneck, the lower bound is the larger of the kth-smallest owner phase across all owners and 349 (the least representative of the last needed positive-label group). At k=1 the cited joint bank attains it. For every k≥2 take the k smallest phases in each owner group. In each L its first phase witnesses the negative label; in each R its second phase witnesses the positive. The first phase of L at the 66 pair also covers the empty setting. This attains the lower bound.

## Replay data for the address intersection

In L order the negative-label effective phase lists are:
```
[94,679,1069,1654], [92,677,1067,1652],
[88,673,1063,1648], [86,671,1061,1646].
```
In R order the positive-label lists are:
```
[349,649,739,1324,1624,1909], [347,647,737,1322,1622,1907],
[343,643,733,1318,1618,1903], [341,641,731,1316,1616,1901].
```
In R order the negative-label lists are:
```
[544,934,1519,2104], [542,932,1517,2102],
[538,928,1513,2098], [536,926,1511,2096].
```
The four additional empty-horizon witnesses in R at 66 are 343,733,1318,1903. To replay, intersect the named owner-support masks from the linked 2,145-phase program with the maximizing phase lists from the full CRT temporal program, then group the resulting indices mod 2,145. Verify all listed fibers have size seven. The minimum banks select distinct effective addresses before taking full representatives.

The result is not about first-stop waiting from a fixed origin, and no actual prime run is asserted.
