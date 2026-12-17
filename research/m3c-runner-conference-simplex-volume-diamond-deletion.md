# Runner M3c: the first volume read that sees the equianharmonic pair

This is the **runner M3c** score/frieze sense, complementing the functional-digraph MC3 part of the [preceding note](https://github.com/eliottcassidy2000/math/blob/5d37c7fb50064ab4022a7af1d717c526156af93f/research/frieze-mc3-tournament-simplex-prime-digit-gluing.md). Use [Euler's score + circulation volume formula](https://github.com/eliottcassidy2000/math/blob/a6d713ced06c0bacf535a273cf9a5d1407f32858/research/m3c-frieze-simplex-score-circulation-volume.md), the archive's [56 marked faces](https://github.com/eliottcassidy2000/math/blob/2712a940827563dd47bc89163314ed91d571d53f/05-knowledge/results/level11_simplex56_frieze_jacobian_20261206/README.md), and the [skew-conference characterization in Belkouche et al.](https://arxiv.org/abs/1906.04672). The volume read below is an application to the marked runner simplex, not a new existence result for conference matrices.

Let S be the ±1 sign matrix of a skew-conference tournament on n vertices, so S²=−(n−1)I. The projective-line tournament of the preceding note has this property: the finite block P has zero row sums, and P²=J−qI by the quadratic-character sum, with q=n−1. The source at infinity supplies the remaining row and column. Switching across a cut conjugates S by a diagonal matrix with entries ±1, preserving the square.

## Every switching gauge preserves both M3c volume factors

For any chosen switching gauge put e=1/√n times the all-ones vector (that is, the unit constant vector), and z=S1/n, where 1 is the all-ones vector. The orthogonal plane spanned by e and Se is invariant under S. The score gradient D=z1ᵀ−1zᵀ agrees with S on that plane and is zero on its orthogonal complement. Consequently the circulation C=S−D is zero on that plane and equals S on its complement. Therefore even though switching changes individual scores, for any real t:
```
det(I+tD) = 1+(n−1)t²,
det(I+tC) = [1+(n−1)t²]^((n−2)/2),
det(I+tS) = [1+(n−1)t²]^(n/2).
```
Thus the entire score volume polynomial and the entire circulation volume polynomial fail to distinguish gauges here, not just their values at t=1. The score carries one of n/2 equal quadratic factors, regardless of which vertex the marked chart makes into a source.

## Delete a triangle and see nothing; delete four vertices and see its type

The determinant of I+S is the normalized volume (Euclidean volume times n!) of the archived origin-plus-rows simplex. For I+S restricted to the remaining indices, it is the normalized volume of the analogous principal chart, **not** the Euclidean volume of a face in the original ambient metric. Let U be the deleted set, k=|U|. Since (I+S)⁻¹=(I−S)/n, the complementary principal minor identity gives
```
det(I+S[complement U]) = n^(n/2−k) det(I+S[U]).
```
For k=0,1,2,3 the last determinant is respectively 1,1,2,4 for *every* tournament on those indices. Indeed the even principal minors contribute 1 for the empty set and 1 per unordered pair, and no four-set enters yet. At k=4 the last determinant is 1+6+Pf(S[U])². It is **16 for a diamond and 8 otherwise**. This is the first deletion order where the principal simplex-volume measurement distinguishes the forbidden real-frieze faces. It sees the diamond hypergraph exactly, not its full signed edge data.

For the eight-vertex level-7 chart, deleting any marked triangle gives normalized volume 32; the two equianharmonic extensions of that triangle give remaining four-dimensional charts of normalized volume 16, and the three harmonic extensions give 8. This is a literal volume test for the two-set indexing the canonical Petersen deletion. Over any projective field with q≡3 mod 4 the distinguished class has (q+1)/4 extensions per marked triangle. No geometrical Mondrian wire, unrestricted tiling algorithm, or complexity collapse follows.
