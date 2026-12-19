# A complete rank signature for shared-column residue quotient arrangements

The [pure higher-order relation law](https://github.com/eliottcassidy2000/math/blob/05b98302f3bc2a31cfa62dfb8d363dc4cf4be9be/research/residue-lift-pure-higher-order-dependence-exact-formula.md) treated a relation space that injects into every test. Drop that hypothesis. The correct invariant for *arbitrary* arrangements is the multivariate coordinate-rank spectrum of the relation space. It is both sufficient and necessary if we can vary the sizes of the shared and private banks. Pair overlaps alone do not suffice, even when the total relation dimension is also given.

As in [Euler's two-quotient law](https://github.com/eliottcassidy2000/absolute-shtuka/blob/c0e123e91a57c846ae1ad6f27739915772cd5e78/research/euler-two-projected-reservoirs-joint-rank-law.md), write the marked dual images U_i≤V*, of dimensions a_i. There are d shared uniform columns and b_i independent private columns for test i. Let E=ker(⊕_i U_i→V*) with projections α_i, not necessarily injective. Define N(t;r_1,…,r_k) to count subspaces T≤E with dim T=t and dim α_i(T)=r_i.

Set μ_r=(−1)^r q^binom(r,2), and J_t(X)=Π_(j<t)(X−q^j). Then the joint full-success probability is exactly
    Σ_(t,r) N(t;r) J_t(q^d)
        Π_i [ μ_(r_i) q^(-(d+b_i)r_i)
              Π_(j=r_i)^(a_i−1)(1−q^(j−d−b_i)) ].
This formula contains the preceding diagonal case by putting r_i=t for all i. It works with zero private columns or zero shared columns.

## Sufficiency and reconstruction of the spectrum

In subspace Möbius inversion, prospective annihilators A_i≤U_i impose Σ dim A_i−s conditions on each shared column, where s=dim(E∩⊕ A_i). Expand q^(ds) by counting linear maps from F_q^d by their image T≤E∩⊕A_i. The map count for a specified image is J_dim(T)(q^d). The choice of annihilators now separates into A_i≥α_i(T), and ordinary q-binomial inversion over each such interval gives the bracket in the formula.

For the converse hold q and a_i fixed. For fixed d put z_i=q^(-b_i). As functions of z_i, the a_i+1 polynomials
    z_i^r Π_(j=r)^(a_i−1)(1−q^(j−d) z_i),    0≤r≤a_i,
are a basis: their least degrees are distinct and their least coefficients are 1. Varying each b_i over nonnegative integers determines the whole multivariate polynomial (infinitely many distinct values in each variable). Thus all coefficients in the product basis are known. Divide out the nonzero factor Π_i μ_(r_i) q^(-d r_i); the coefficient is then Σ_t N(t;r) J_t(q^d). Vary d. The monic polynomials J_t of distinct degrees are also a basis, so every N(t;r) is determined. This shows that two arrangements have identical joint full-success probabilities for every shared/private size iff their coordinate-rank spectra agree. Probabilities for subsets of the tests follow by sending the other private bank sizes to infinity.

## Same pair ranks, different answers

In a three-dimensional dual space, take either the three coordinate planes, or three distinct planes through one common line. Each test has dimension 2, every pair meets in dimension 1, and the sum map has a three-dimensional relation space in both cases. With two shared columns and no private bank, success requires a rank-two map whose kernel line lies outside the union of the three planes. There are (q−1)² allowable lines in the coordinate example and q(q−2) in the pencil. This is inclusion–exclusion on projective lines: the one common line in the pencil changes the union size by one. Each allowable kernel gives (q²−1)(q²−q) maps. At q=2 the pencil never succeeds, whereas the coordinate planes do. Thus even the overall relation dimension plus every pair overlap can miss a genuine gluing obstruction.

The [marked seam versus pairwise shadow](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md), [whole-coordinate matching](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/2026-12-12-shannon-marked-reads-and-common-witnesses.md), and [integral versus coarse reads](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/hardy-cross-session-index.md) are method parallels. This is a finite-field rank signature of named residue tests, not Frobenius descent.

## Finite tomography, all coranks, and a surviving cross-ratio

Only d=0,…,dim E and b_i=0,…,a_i are needed for recovering the spectrum. The latter grid is enough for the polynomial interpolation in the proof, and J_t(q^d) vanishes when d<t and is nonzero at d=t. Thus the second interpolation is triangular. For any *fixed* d, the private grid already identifies the full joint corank distribution of the shared projected matrices: if their coranks are k_i, the conditional chance of final success is
    Π_i f(k_i,b_i),   f(k,b)=0 for b<k and
    f(k,b)=Π_(j=0)^(k−1)(1−q^(j−b)) for b≥k.
The matrices of these one-dimensional transforms, indexed by b and k from 0 through a_i, are triangular with nonzero diagonal. Invert them successively in the named coordinates. Applying the usual rank transition to any private banks then determines their joint final coranks as well.

Even this complete probabilistic signature need not recover the underlying geometric arrangement. For one-dimensional tests the law is exactly the represented matroid's rank function: for a subset I the chance all its tests fail is q^(−d rank(Σ_(i∈I) U_i)−Σ_(i∈I)b_i); all joint outcomes follow by finite inclusion–exclusion. Consider four ordered distinct lines on the projective line, represented by 0, ∞, 1, λ with λ distinct from 0 and 1. For q≥5 two different λ give nonisomorphic marked arrangements (a projective transformation fixing 0, ∞, 1 is identity). Nevertheless both have the same rank function min(|I|,2), hence identical rank laws and identical reconstructed relation spectra for all shared/private bank sizes. The missing object is the cross-ratio: it remains visible to the actual named frames even after every such probability probe. Thus the probabilistic read is complete for rank statistics but not for projective gluing.
