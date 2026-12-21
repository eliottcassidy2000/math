# All fixed erasure budgets for the full dyadic endpoint chord

Extend the [dyadic chord fault budgets](gauss-gilbreath-dyadic-chord-sharp-fault-budgets.md). Take a full band of length h≥2, on its n=2h+1 named labels, and use distinct pair comparisons only. With e≥1 announced erasures the exact fixed budget is
```
ceil(n(e+1)/2),     1≤e≤n−2.
```
For e≥n−1 no bank exists. This applies already to deciding silence of the full band, not only reconstructing all its bits.

**Lower bound.** A changed word supported at any single active label makes the chord comparisons nonconstant: the singleton crosses some but not all of the seam edges. Hence its singleton must retain some queried edge after e erasures. Every vertex needs degree ≥e+1; summing degrees gives the bound, and distinct comparisons forbid degree ≥n.

**Construction.** The standard minimal-edge k-connected graph (Harary graph, k=e+1) on n vertices has ceil(kn/2) edges and is k-vertex-connected. Consequently it is k-edge-connected and remains connected after e erasures; simply recover all label differences along the remaining paths. This applies also to odd n and odd k, where the ceil is essential. Source: F. Harary, [The Maximum Connectivity of a Graph](https://doi.org/10.1073/pnas.48.7.1142), Proceedings of the National Academy of Sciences (1962). For k=1 the construction would not apply, and the no-fault chord bank is the separate optimum in the preceding note.

The same proof applies to the strict band with at least two chords and n=2(L+1) active labels: singleton cuts are still bad. More generally, one can replace e+1 by 2t+e+1 for t wrong answers and e announced erasures, provided this value is at least 2 and at most n−1. Indeed the exact small cut needed for confusability is then 2t+e, and full k-edge connectivity is sufficient. Thus all fixed mixed-fault budgets follow from one graph construction. This statement concerns binary endpoint observations and no repeated pair, not a lower bound for the subset of actual prime-ending words.
