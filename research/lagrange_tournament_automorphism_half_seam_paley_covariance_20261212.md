# Actual tournament symmetries span at most half the middle-seam directions

Fix a tournament on m≥3 marked middle ports and restrict the unknown matching to permutations in a subgroup G of its automorphism group. Over the reals the affine span of these permutation matrices has dimension at most **(m−1)²/2**, half the unrestricted seam dimension. Equality holds precisely when G is transitive on directed arcs. Paley tournaments attain it. In that case the covariance has an additional oriented term that does not occur when the seam is uniform over all permutations.

This refines the [unrestricted seam calculation](https://github.com/eliottcassidy2000/math/blob/54c88dfc304922829d81c3052e6ab383dc475287/research/lagrange_tournament_tiling_alignment_tensor_polytope_20261212.md) and is distinct from the [integral Smith data of unrestricted swaps](https://github.com/eliottcassidy2000/abstract-structures/commit/6c67f245fa92d5800dbefda9915bfbd22cef199d). In particular this is not the [even-permutation restriction](https://github.com/eliottcassidy2000/abstract-structures/commit/2e6d8c356684462d147ac4e6da1083e6b556fe4b), which has full integral span from five ports onward. The subgroup restriction is essential: independent markings may produce any relative matching, not just automorphisms of one tournament.

## Sharp half-space bound

Let s be the number of orbits of G on middle vertices. Since an involution swaps some pair and would reverse its arc, G has odd order by Cauchy's theorem. Squaring is a bijection in an odd-order finite group. Thus the Frobenius–Schur indicator of a nontrivial irreducible character is zero: its defining average of χ(g²) equals the character average. By the [classical indicator criterion](https://math.mit.edu/~etingof/representationtheorybook.pdf#page=100), nontrivial complex irreducibles occurring in a real representation come in distinct conjugate pairs. (The group argument uses only odd order.)

For the vertex permutation representation, the trivial multiplicity is s. Let d_i and b_i be the complex dimension and multiplicity of one member of each remaining pair; the other has the same multiplicity. The real affine dimension of the matrices P_g equals the complex dimension of the span of P_g−I. By the finite group algebra decomposition this latter dimension is 2 Σ_i d_i²: differences are exactly the image of the augmentation ideal, with one full matrix algebra for each distinct nontrivial constituent, regardless of multiplicity. Since m−s=2 Σ_i b_i d_i,

    dim aff{P_g} = 2 Σ_i d_i² ≤ (m−s)²/2 ≤ (m−1)²/2.

Equality in the final bound means s=1 and exactly one conjugate pair, each of multiplicity one. The commuting algebra on the complex vertex space then has dimension three. Its dimension also counts the orbits on ordered vertex pairs, since commuting with all permutation matrices means being constant on those orbits. A transitive tournament group already separates the diagonal, arcs, and reversed arcs, so exactly three orbits is equivalent to transitivity on arcs. Conversely, for m≥3 arc transitivity implies vertex transitivity: otherwise all arcs would be from one vertex orbit to a disjoint orbit, so neither orbit could contain two vertices. It then gives exactly three ordered-pair orbits and hence equality. For a product family XP_gY the bound can only decrease under this linear map; invertible X,Y retain equality.

## What the Paley covariance still remembers

Let G be arc transitive, W the real sum-zero space, and K the skew adjacency (K_ij=1 for an arc i→j, −1 for its reverse, 0 on the diagonal). Vertex transitivity makes its rows sum to zero. The commuting algebra on W is spanned by I_W and K; on the full space the three orbits give the all-ones matrix as the third basis element. Since K² is symmetric it is scalar on W; the squared Frobenius norm m(m−1) gives K²=−m I_W. Thus J=K/√m is an orthogonal complex structure on W.

For centered real middle vectors x,x',y,y' and uniform g∈G, averaging the conjugates of y y'ᵗ orthogonally projects it onto the span of I_W and J. As their squared Frobenius norms both equal m−1, this gives the exact formula

    E[(xᵗP_g y)(x'ᵗP_g y')]
      = [(xᵗx')(yᵗy') + (xᵗJx')(yᵗJy')]/(m−1).

The means vanish on W. The second product is the orientation correlation: it can survive even when the Euclidean inner products are zero. For example take unit vectors x=y in W and x'=y'=Jx. The unrestricted permutation covariance is zero, whereas this covariance is 1/(m−1). The sign of J itself is not determined by this test (it appears twice), so this is not a reconstruction of an orientation from unmarked covariance. The statement is an exact Gram-tensor correction, not a spectral-point price.

For a Paley tournament on F_q with q≡3 mod 4, translations and multiplication by nonzero squares are arc-transitive, giving equality and the formula. The label Frobenius x↦x^p preserves squares, normalizes the affine group and preserves K, so it preserves the oriented term under simultaneous transport. This is an honest finite Frobenius *on the port labels*, not a semilinear map on a bundle of matrices. Direct enumeration checked the covariance formula on the 250 affine permutations across q=3,7,11,19. No claim about a global shtuka or a tensor-rank exponent is made.
