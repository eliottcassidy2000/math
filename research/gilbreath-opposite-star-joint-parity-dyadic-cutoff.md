# A replacement parity mark halves the exact dyadic cutoff

The [shifted staircase law](https://github.com/eliottcassidy2000/math/blob/699c59957e2895288eed2741d43612fbb555769d/research/euler-opposite-star-uniform-state-staircase-clock.md) gives independent bits X_j, j=1,…,m, for a uniformly chosen opposite-star interval state, with replacement count R=sum X_j and distance D=sum jX_j. [Gauss's scalar cutoff](https://github.com/eliottcassidy2000/math/blob/69b01ed73a8c51e3bdfca630bf24a4bdc5d26437/research/gauss-opposite-star-staircase-rank-clock.md) says D mod b is uniform iff b is dyadic and b≤2m. **The pair (D mod b,R mod 2) is uniform iff b is dyadic and b≤m.** Assume m≥1. In particular a single replacement mark detects information invisible to the unmarked distance at the entire top dyadic layer.

For `ζ=exp(2πi/b)` the joint Fourier coefficient at (a,c) is
```
2^(−m) prod_(j=1)^m (1+(−1)^c ζ^(aj)).
```
For dyadic b>1 the c=0 characters vanish as in the scalar result. For c=1, a factor vanishes iff j is a multiple of the order of ζ^a. If m≥b every such order fits; if m<b the coefficient with a=1 survives. The case b=1 is just a nonempty fair parity. Nondyadic b is already excluded by the scalar marginal. More generally, joint uniformity mod (b,d) in distance and replacements is impossible for d≥3: the replacement marginal has primitive Fourier factor `((1+exp(2πi/d))/2)^m≠0`.

## Exactly one row short: only two residues carry the defect

At m=b−1 and b dyadic with b≥2, the c=1 coefficients vanish for every even a, and are all **b/2^(b−1)** for odd a. The latter identity follows from `prod_(j=1)^(b−1) (1−ζ^(aj))=b` since multiplication by odd a permutes the nonzero residues. The sum of the odd characters is the difference of point masses at 0 and b/2, multiplied by b/2. Fourier inversion therefore gives the full law:
```
Pr(D≡r, R≡s) =
  1/(2b) + (−1)^s b/2^(b+1) · (1[r=0]−1[r=b/2]).
```
Both marginal clocks are exactly uniform. Only the two named distance residues carry correlation with the replacement parity; conditioning on any other residue gives a fair bit. The total variation from the independent uniform pair is exactly **b/2^b**. As soon as the missing row of length b is included, it changes replacement parity without changing distance mod b and erases the correlation.

This makes a quantitative version of the [marked atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) phase/clock distinction and of the [isolated three-register read](https://github.com/eliottcassidy2000/math/blob/d76544224d63cb2f978f5b3fc2a893fb4579627e/research/gilbreath-gaussian-parity-cut-series-and-cubic-reads.md): exact marginal agreement does not imply exact joint agreement. The sampling law here is uniform over interval states, not uniform over geodesics, and it is unrelated to actual prime adjacency.
