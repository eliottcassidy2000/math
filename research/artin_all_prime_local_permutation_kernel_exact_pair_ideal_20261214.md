# Exactly what every local permutation lattice forgets

Let G=∏P_i be any finite abelian group written as its primary factors. Write B_i for the free lattice on transitive P_i-sets, and K_i for its kernel of all cyclic-subgroup marks (equivalently the rational character kernel). In B(G)=⊗B_i, the exact kernel of simultaneous isomorphism of permutation lattices over every Z_ell is

    sum_{i<j} K_i ⊗ K_j ⊗ (tensor of all remaining B_a).

Here “kernel” means that the positive and negative parts of any element have locally isomorphic permutation modules, and conversely. In particular, **all local lattices determine the finite G-set if and only if at most one primary factor is noncyclic**. This upgrades the full-mark examples of [Kaczynski](https://github.com/eliottcassidy2000/math/blob/4ebc3fda818ebfdfdf8fbcc23b2f7eb3773a9878/research/artin_integral_all_prime_permutation_gluing_sharp_144_20261214.md) and [Euler](https://github.com/eliottcassidy2000/math/blob/e78e143f8e7275ec4990db2a284eb7049a4a6fde/research/artin_all_prime_local_aliases_arbitrary_arity_sharp_proper_marks_20261214.md) to a complete kernel statement, without assuming proper marks agree.

## One local chart

Fix ell and write G=P×A with P the ell-primary factor and A of order prime to ell. The possible marks of an ell-locally compared pair on U×C with U≤P and C≤A cyclic must agree. To see this, take the modular Brauer quotient at U: invariant orbit sums that are not U-fixed are transfers from proper subgroups, and transfers have zero coefficients on U-fixed basis elements. The quotient is the permutation basis of U-fixed points. For a generator of C, the lifted prime-to-ell eigenvalue sum is the number of fixed points, exactly, not only modulo ell.

Conversely suppose these marks agree. Write the virtual pair difference Σ_W [P/W] ⊗ z_W with z_W a virtual A-set. For each C the numbers mark_C(z_W) vanish by triangular inversion in the matrix of P-marks at all U. Thus each z_W has zero rational permutation character. The ring Z_ell[A] is a product of unramified discrete valuation rings (finite étale, since A is abelian of order invertible in Z_ell). A permutation lattice over it splits into finite free modules over those factors; their ranks are determined by extension to Q_ell, hence by the rational character. Consequently, for each W, the actual A-packets in the two actions with primary stabilizer W give isomorphic tame lattices. Tensor each such isomorphism with Z_ell[P/W] and sum. This gives an isomorphism of the original two lattices: it does not require cancellation of auxiliary representations.

## Intersect the charts over the integers

The cyclic-mark map of B_i has free image, so choose a free complement D_i with B_i=K_i⊕D_i. In the resulting tensor direct sum, the ell_i-chart retains precisely the components whose K-indices form a subset of {i}: it uses the full primary mark matrix at i and the product of cyclic-mark maps elsewhere. These maps are injective on the retained summands, since full marks are injective and cyclic marks are injective on D_i; tensoring the free lattices preserves injectivity. At primes outside |G| only the all-D component is retained. Thus the common invisible summands are exactly those with at least two K-indices, proving the formula integrally.

For a primary factor let b_i be its number of subgroups and c_i its number of cyclic subgroups, including the trivial subgroup. The cyclic-mark map has rank c_i by the triangular submatrix indexed by cyclic domain and test subgroups. So the invisible rank is

    ∏b_i − ∏c_i − Σ_i (b_i−c_i) ∏_{j≠i}c_j.

Equivalently an all-prime comparison sees **exactly** the marks at subgroups with at most one noncyclic Sylow part: those marks are all visible by the local chart argument, and together they imply every local isomorphism. Over Q the remaining marks are independent coordinates, although their integral image need not equal the coordinate lattice. For C₂³×C₃³ there are 16 and 28 subgroups, respectively, of which 8 and 14 are cyclic; the invisible rank is 8·14=112. The top-only relation is one direction among these 112, not a proxy for the entire defect.

## Archive transfers

- [Polar peeling over two fields](https://github.com/eliottcassidy2000/abstract-structures/commit/143e7c1381913ec2d755ab2981b5b0649f8e5b76): one extra chart can reveal a hidden component, but only if the chart really probes its carrier.
- [Fiber alphabets and carry-free exact scores](https://github.com/eliottcassidy2000/abstract-structures/commit/6df86fbf1ee20e74df52064090a6f1d17066ac14): separate the number of independent residuals from the number of physical records. Here the count of joint aliases is a lattice rank, not the least size of a positive realization.
- [Cyclotomic read of augmentation layers](https://github.com/eliottcassidy2000/abstract-structures/commit/5bedae1f1fbfb15d24a6e2d8bd2bf09c2f64ebe0): the subgroup-indexed read is stronger than an aggregate orbit-size census. The exact kernel here is organized by primary subgroups, not just orbit sizes.

This identifies the algebraic information lost by independent integer-prime charts for finite abelian carriers. It does not supply an arithmetic Frobenius or an absolute shtuka.
