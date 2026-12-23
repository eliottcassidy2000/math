# Full-spark 16×8 chart can have arbitrarily deep zero Gram reduction
2026-12-23. Follow-up to Gauss's distinct Plücker minors and full-spark prime threshold https://github.com/eliottcassidy2000/math/commit/4b4812db8a5bca9b3e5ac6c14ca4afa3d9e2c9. Roots: commensurate phase induced cuts, determinantal trace-norm full configuration, signed Gram positive continuation.

Theorem. If p≡1 mod4k, then for every a>=1 there is an integer 2k×k matrix V such that every k×k row minor is a p-unit, but V^t V≡0 mod p^a. In particular no finite-depth positivity estimate for the Gram lattice follows merely from full-spark overlap rank, even with all minors units.

Proof: choose y of exact order4k in Z/p^a (lift a primitive residue via Hensel), x=y² of order2k. Index rows i=0,...,2k−1 and columns j=0,...,k−1; take V_ij=y^i x^(ij) mod p^a, and choose integer representatives. Any k chosen rows equal nonzero unit row multipliers times a Vandermonde on distinct x^i modp, so its determinant is a unit. But
(V^t V)_(j,l)=Σ_i x^(i(j+l+1)) =0 mod p^a,
since 1<=j+l+1<=2k−1 and x^(j+l+1)−1 is a unit. The geometric sum vanishes exactly. This is a full-spark maximal isotropic evaluation code in the reduction, with arbitrary depth of isotropy in the integer Gram, although over the reals the lift spans k dimensions and has positive definite Gram.

At k8 choose p97 (32 divides96), giving exactly the 16×8 trace-bank dimensions. Normalize the first eight rows to I via their invertible right basis over Z_p, obtaining lower 8×8 block B. Full spark means all square minors of B are units; nevertheless I+B^t B≡0 mod p^a, so the two complete local charts jointly cancel to arbitrary depth. Cauchy-Binet gives det(V^t V) as sum of the squares of all 12870 full-spark minors, divisible by p^(a k), so this is substantial cancellation, not a missing unit or unmarked scalar accident. The raw embedding retains its rank in every chart.

For odd number of rows n=2k+1 an even simpler construction works whenever n divides p−1, using ordinary Vandermonde exponents 1,...,k on n-th roots, without half-power row multipliers. The extra 1 in the exponent range avoids frequency 0 directly.

This complements the Plücker census by isolating a distinct gluing axiom: local full-spark coverage and Gram positivity/absence of isotropic cancellation are genuinely independent. To recover the latter one must also retain the relevant bilinear mark or constrain its reductions. No global shtuka realization claimed.
