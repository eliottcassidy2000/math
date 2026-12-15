# The terminal collar's residue-rank condition is an exact Pascal row test

Use the [single-column borrow rule](https://github.com/eliottcassidy2000/math/blob/c81ad002742e13a0938117affe4c2bcd6511bd99/research/gilbreath-terminal-collar-single-column-borrow-and-residue-budget.md). Let n₀=(s−e) mod P and W=P−e. Denote by A the set of corrected odd pulse residues; let U be the **missing** residues u in the high range n₀<u<W. The named-residue condition already forces 0,…,min(n₀,W−1) into A.

If n₀<W−1, a new necessary condition is that the binary Pascal rows
```
v(u) = (binom(u,0),…,binom(u,n₀)) mod2,   u in U,
```
are linearly independent. This exactly characterizes when the available column directions from the single-column lemma span, not when the actual prime unfolding matrix has full rank.

Indeed, in the low P-bit interval the no-borrow vector of residue j≤n₀ at a high u is just I_j^(n₀)(u), the degree-n₀ Newton interpolation polynomial for the unit at j. Once all occupied unit directions are removed, direction-spanning is equivalent to full row rank of the evaluation matrix on U of these interpolation polynomials. Their evaluation matrix at 0,…,n₀ is the identity; passing between this basis and the binomial basis is invertible. This proves the exact criterion.

A useful explicit obstruction comes from the smallest dyadic Q>n₀, including Q=1 when n₀=0. By Lucas every v(u) is Q-periodic. Hence **among missing high residues no two may agree modulo Q**. In particular, if n₀=0, all but one of the W clipped residues must occur in the corrected odd support, even though the direct low-range test only forces residue zero. More generally let k_x count high clipped residues congruent to x mod Q. At least max(k_x−1,0) of those must occur in the corrected odd support, separately for each x, and global row rank further bounds the total number of missing residues by n₀+1. A deterministic before-search test is to run binary elimination on these small row vectors; chart membership is recognized by submask containment. No new prime replay is necessary because this uses the same anchored full-rank premise.

This constrains the geometry of any hypothetical mixed collar. It does not imply global exclusion of such collars or recover integer trajectories from parity.
