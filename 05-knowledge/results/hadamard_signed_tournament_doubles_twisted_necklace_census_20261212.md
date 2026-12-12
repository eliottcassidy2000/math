# Independent internal signs give exponentially many skew-cospectral tournaments

Extend [the physical pair inverse](./hadamard_tournament_inverse_signed_uniform_pair_doubles_20261212.md) by allowing each pair's internal sign ε_i independently. Write E=diag(ε_i). The signed double has matrix Σ_i ε_i J on the individual pairs and cross comparisons B_ij s t as before. Its inverse is the uniform double of the **cut-switched** base EBE, with reversed internal signs on the pairs. Indeed the same square-zero calculation uses (ε_i J)^(-1)v=ε_i u, so the off-pair coefficient of the inverse is ε_i ε_j B_ij. In the orthonormal pair basis, the signed matrix is [[0,−E],[E,2B]]. Its skew characteristic polynomial is det((t²+1)I−2tB), independent of every internal sign. All such inverses are physical and all the original unsigned base comparisons remain available in the marked signed form.

## Exact unmarked quotient for a transitive base

Let B be the transitive order on n≥3 base vertices. By the previous inverse reconstruction, isomorphism of signed doubles is exactly isomorphism of the switched base tournaments. The signed product on each ordered triple of base comparisons is unchanged by switching, and on the transitive base it records the cyclic order of those three vertices. A permutation preserving all those cyclic orientations is a rotation of the original circular order. Moving the first vertex of the base order to the last changes its comparison with every other vertex, so at the level of signs the rotation is
```
(ε₁,ε₂,…,ε_n) → (ε₂,…,ε_n,−ε₁).
```
After n steps this negates all signs, which does not change EBE. The derived bits
```
δ_i = ε_i ε_(i+1) for i<n,      δ_n = −ε_n ε_1
```
have product −1, determine ε up to global sign, and rotate without a twist. Thus unmarked types are precisely ordinary binary necklaces of length n with an odd number of negative beads. Converse reflects the necklace (reversing the transitive order reverses every arc). The inverse characterization ensures these statements are intrinsic to the physical lifted tournaments, not just to a choice of markings.

## Exact census and first converse split

By Burnside, the number of classes is
```
(1/(2n)) Σ_(m|n, m odd) φ(m) 2^(n/m).
```
For a reflection-fixed rotation orbit, summing fixed points over all n reflections counts that orbit n times. For odd n each reflection has one fixed position, which must carry a negative bead, and freely paired remaining positions. For even n only the n/2 reflections with two fixed positions contribute, and exactly one of their two positions must be negative. Hence the number of self-converse classes is 2^floor((n−1)/2). The number of genuine converse pairs is half the difference. In particular one real class becomes two at small sizes, but the chiral classes grow exponentially: n=6 is the first genuine pair, with four self-converse classes and one converse pair. All six shapes have the same skew polynomial.

A Hamiltonian subset DP confirms that the two n=6 converse shapes share 526,425 paths in their signed form and 64,773 in their uniform inverse form. The all-positive shape has 513,669 paths versus just one in its inverse. Thus in one all-order, physically invertible family there are two independent types of information loss: the skew spectrum forgets the entire necklace, while the path count can still see the scale yet cannot see handedness. For n=7 and 8 the respective nine and twelve classes up to converse have distinct signed Hamiltonian totals by exact subset DP; this small-order injectivity is not claimed beyond the tested regime.

## DP recipe

For each chosen sign necklace representative, build the 2n-vertex skew sign matrix by the stated formulas. Initialize F({v},v)=1, and for every endpoint w sum F(S−{w},v) over v→w. Compare the final endpoint sum across the dihedral necklace representatives. All computations quoted use exact integers. There is no assumption that skew-cospectral shapes share any other statistic.
