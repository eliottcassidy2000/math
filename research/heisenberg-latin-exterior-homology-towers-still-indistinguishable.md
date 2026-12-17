# The two Heisenberg Latin sheets also evade the entire unmarked dyadic homology tower

Combine the [all-precision involution-pair theorem](https://github.com/eliottcassidy2000/math/blob/cb8eb9ce2f11f684d0b38f6b7b1d31a80da9c528/research/ramanujan-one-dyadic-factor-exterior-homology-all-precisions.md) with the [split and field Heisenberg pencil comparison](https://github.com/eliottcassidy2000/math/blob/9cba91573b4847bfc14e671d95138627f7d54b32/research/latin-tournament-same-smith-and-order-spectrum-heisenberg-pencil.md). The group for each sheet is C₂×H, with H respectively UT₃(F_p)² or UT₃(F_(p²)) for p odd. Both odd factors have N=p^6 elements and exponent p. Their marked Latin rules have the same Gram and integral Smith reports, but ordered permutation counts first separate at p² ports.

Here the **full augmented simplex of the regular G-action**, not the selected Latin filling, gives the **same graded homology inverse system** for both groups, if pair names are forgotten. This compares reduction maps and which classes come from the integral lattice, not just dimensions or numerical bad-orbit counts.

The unique involution is central, so the pair names carry a regular H-action. At every precision, cardinality 2j has elementary two-homology of the dimension of the H-invariant j-pair cycles from the linked theorem. By exactness of taking odd-order invariants on the paired simplex, the Betti polynomial in half-cardinality is the orbit polynomial divided by 1+t:

    P(t)=[(1+t)^N + (N−1)(1+t^p)^(N/p)]/[N(1+t)].

Here only the identity and the order-p rotations contribute. In particular for 0≤j<N, with k=floor(j/p), the common dimension is

    [binom(N−1,j) + (N−1)(−1)^(j+k) binom(N/p−1,k)]/N.

The expression follows by partial alternating summation of the coefficients after division by 1+t. Odd cardinality has zero homology.

At even j the odd-order average commutes with integral reduction. The all-precision identification turns the system into one constant vector space with identity maps. At odd j, insertion in the top digit identifies the vector space at each level, but reduction is zero. Thus any vector-space identification at each j gives an isomorphism of the graded inverse systems, including the image of the integral lattice. It does not give a marked chain isomorphism. The two groups' selected multiplication sheets still differ by 2(p+1)p³(p²−1)! ordered assignments at the first separating permutation size, exactly as before.

At p=3 the dimensions in cardinalities 0,2,4,6,8 are 1,0,364,88,088,15,921,906. In particular 364 tetrahedron classes persist, while all 88,088 cardinality-six classes are lost at each reduction, for **both** groups. These values are exact integer coefficients of the displayed polynomial. The persistence law is an actual application of the one-involution boundary calculation; it is not inferred merely from the earlier element-order calculation on faces.

This sharpens the gluing distinction. Even keeping all unmarked homology and transition maps cannot in general replace the marked ordered register. Recovering that register, or imposing a separate relationship to it as part of a reconstruction, is a different operation from raising precision. No statement about absolute shtuka existence or isothermal realization is used.
