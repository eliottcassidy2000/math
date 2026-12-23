# Alternating tournament triangle tensor: exact rank and two possible real radical geometries

Rotation 74/223 (048). Source inspiration only: a stack of matrices is not its separate marginals. No tensor-isomorphism cryptographic analysis. This is a real alternating 3-form built from the tournament's signed edges.

Let A be the real skew adjacency of a tournament, A_ij=±1 off diagonal, zero diagonal. Define alternating tensor
      T_ijk=A_ij A_jk A_ki
(with repeated indices zero). This is a triangle PRODUCT sign, NOT the cyclic/transitive indicator. It is invariant under reversing every edge across a cut because any triangle crosses in zero or two edges.

**All-order theorem (n≥3):** the flattening x↦i_x T has rank n for odd n and rank n or n−1 for even n. In the latter defective case, its one-dimensional radical is exactly one of two types:
1. Constant all-ones line, iff A Aᵀ=(n−1)I, a skew conference tournament. In particular n must be divisible by4.
2. Balanced ±1 line x (half each), iff A diag(x) Aᵀ=−diag(x). In its two shores A=[[P,B],[-Bᵀ,Q]], then
      BBᵀ=I−P², BᵀB=I−Q², PB=BQ,
so B invertible. The line preserves two opposite-sign shores, not a scalar uniform frame.
Both descriptions are exact converses.

## Proof of rank and classification
Switch at a chosen root r so it dominates all remaining vertices. Let C be the skew matrix on the other n−1 vertices. Then T_rij=−C_ij, so any radical vector has remaining coordinates in ker C. Every even principal skew matrix of a tournament is invertible over Q or R: its Pfaffian is a sum of an odd number (2k−1)!! of ±1 signs, hence odd and nonzero. Thus if n odd, C even invertible and the remaining coordinates vanish; then root coordinate also vanishes because a pair outside r has T_rij≠0. If n even, C odd with rank n−2, one-dimensional kernel (cofactor vector of signed deletion Pfaffians), each coordinate nonzero. The radical of T has at most dimension1 since its restriction away from root is injective. A nonzero radical has all coordinates nonzero: each root restriction is a nonzero multiple of the cofactor vector; a vector supported on a single root cannot be radical.

For any such x, let D=diag(x), S=Σ_i x_i. Contracting T on distinct j,k and taking the known nonzero A_jk factor gives exactly
      A D Aᵀ = S I−D.
The diagonal already holds since A_ji²=1 off diagonal. As Aᵀ=−A, this gives A D A=D−SI, so (A D)²=D²−SD. A D commutes with its square; every off-diagonal entry of A D is nonzero, forcing x_i²−Sx_i independent of i. There are at most two coordinate values.
- If all equal, divide by the common value to get conference condition. Normalize root by switching; remaining tournament is regular with pairwise common out-neighbor count (n−4)/4, forcing 4|n. (Orthogonality to root forces zero row sums, and the other rows' inner products give the common count.)
- If two distinct values a,b, they sum to S. With multiplicities s,t, (s−1)a+(t−1)b=0. Since all nonzero and n≥4, s,t≥2 and a,b opposite in sign. Sylvester inertia under invertible A congruence says D and SI−D have same numbers of positive/negative entries. But SI−D exchanges a and b, so s=t. Hence a+b=0. Rescale to ±1, obtaining exact split condition and block equations.
For the latter, −P² is positive semidefinite so BBᵀ=I−P² positive definite, hence B nonsingular. Conversely either identity makes every off-diagonal contraction vanish, so supplies the radical. No other real defect types exist.

A useful finite criterion with one root: signed principal Pfaffian kernel v of C, then defect iff all off-diagonal entries of C diag(v) C equal one constant; the root coordinate is that constant. This is a direct public tournament test, not a generic tensor isomorphism procedure.

## Exact small-order census
| n | ordinary classes | defective classes | conference | balanced split |
|---:|---:|---:|---:|---:|
|4|4|4|2|2|
|6|56|6|0|6|
|8|6880|36|4|32|
All odd orders are full rank by theorem. Labeled n4 all64 defective; n6 exactly3840 of32768 defective (all split). Canonical n8 enumeration contains 6844 full-rank and36 defective. Under cut-switching AND relabeling, n4 defects are two equivalence types (2 ordinary classes each), n6 one transitive-switch type (6 classes), n8 exactly three: two balanced split types (16 classes each, one the transitive-switch family), one conference type (4 classes). To reproduce use min over root-normalized remaining tournament canonical masks, canon by sorting degree classes then minimizing upper-triangle mask over permutations within each tied class. At n8 the three masks are 0 and67921 (split),85298 (conference). These are canonical masks in this specific ordering only.

## Archive and peer direction
- [Binary tournament tensor component rigidity](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/binary-tournament-tensor-component-rigidity.md): here the signed split shore is a necessary and sufficient flattening defect, rather than mere component support.
- [Cyclic contractions with more factors](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/tournament-matrix-tensor-holonomy/cyclic-contractions.md): the three-factor triangle product now has exact radical classification.
- [Self-converse skew spectrum](https://github.com/eliottcassidy2000/abstract-structures/blob/main/frontier/self-converse-paired-skew-gram-and-pfaffian-bits.md): a different two-shore block action, contrasted here by the split anti-isometry.
- Peer [elliptic Gram-cospectral moments](https://github.com/eliottcassidy2000/math/commit/4f1151c906ecae2ced6194e3ea6ccc404b62173e): marked triangle sign correlations supplement ordinary Gram spectra; our tensor has one extra real radical bit at certain even sizes.

In finite odd characteristic principal Pfaffians may vanish and inertia is unavailable; the theorem is over the reals, not a general finite-characteristic bound. Nor is it a proof of BSD, Chan–Pak or an absolute shtuka construction.
