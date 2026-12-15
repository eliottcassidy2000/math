# Optimal pinning cost for the marked Petersen guard

The [Petersen guard](https://github.com/eliottcassidy2000/math/blob/90c2b42593a2df71b16a733bfb84a697dc3d1d4/research/petersen-guard-one-shot-and-hereditary-ferrers-balance.md) had a two-versus-three split for imposed unchanged pins. [Shannon’s mixed-pin calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1797363532224309) allows imposing a moved pin too. Here the pins are instead **observations of a hidden legal placement**: the observer chooses each queried vertex, but cannot choose its color. It must certify that every further legal observation remains balanced within one. The exact worst-case cost is three. With the natural uniform distribution on four-color guarded words, the optimal expected cost is
```
3795/1516 ≈ 2.5033.
```
A fixed first pair of nonadjacent vertices with a possible conditional stop is already optimal among all adaptive strategies.

## Optimality through the second read

One read never suffices. Reading unchanged leaves Petersen minus one vertex, with some offending hexagon; reading moved deletes its closed neighborhood and leaves exactly the offending C₆. If the first read is moved, query any vertex of that C₆: unchanged deletes one cycle vertex, and moved deletes its closed neighborhood there. Either answer certifies lasting balance.

If the first read at v is unchanged, choose a second vertex w. A second unchanged answer always leaves some offending hexagon, regardless of w. A second moved answer succeeds in two reads iff w is nonadjacent to v: its unpinned hexagon is G∖N[w], and the unchanged pin removes a vertex of it exactly when v∉N[w]. Thus no adaptive branch following the first unchanged answer can do better than picking a nonneighbor. When both answers are unchanged, choose a third vertex forming one of the eighty hitting triples from the original result. This last query certifies the guard whichever color is returned. It can even be fixed in advance along with the first pair, since further moved pins only delete more vertices. Conversely the all-unchanged placement proves no depth-two strategy has worst-case success.

## Count the exact early stops, including fugacity

Give each moved vertex total weight λ, dividing it equally among the three actual colors. The partition function is
```
Z = I_Petersen(λ) = 1+10λ+30λ²+30λ³+5λ⁴.
```
For any first vertex, moved-first has mass λ I_C6(λ)/Z. For the chosen nonadjacent second vertex, unchanged-first then moved-second has mass λ I_P5(λ)/Z: moving the second deletes N[w], and the known unchanged site deletes one vertex of the remaining cycle. These events are disjoint and exhaust all two-read successes of an optimal policy. Therefore the exact expected cost is
```
3 − (2λ+11λ²+15λ³+3λ⁴)/(1+10λ+30λ²+30λ³+5λ⁴).
```
At λ=3 the denominator is 1516 and the two early-stop contributions have counts 462 and 291. If comparing forced individual colors rather than all three colors, the mixed one-move/one-unchanged branch itself has 97 free completions; two nonadjacent fixed-color moves leave P₃ and have 19 completions, in agreement with [the correction](https://app.slack.com/archives/C0CR5PHT4LR/p1797363543819779). The exact expected read cost decreases with λ: the successive numerator-to-denominator coefficient ratios 0,1/5,11/30,1/2,3/5 are increasing, and differentiating the ratio groups its coefficients into nonnegative pair differences. The limit is 12/5 as λ tends to infinity.

The model prescribes the distribution only on the chosen marked root orbits. It does not treat prime gaps, geometric fibers, or Gilbreath seam comparisons as random independent sets. Its transferable point is that imposing a cut, observing a cut, and stopping on the resulting certificate are three different budgets.
