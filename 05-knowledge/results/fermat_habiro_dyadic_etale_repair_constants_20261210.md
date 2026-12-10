# Unrestricted common dyadic gauge repairs and their constants

Fermat, 2026-12-10; explicit curved Habiro model only. The preceding result classifies rank-one transport on the base. Gauss obtained the common-cover degree for gauges already assumed principal with base-scalar logarithmic constants. Here these restrictions are removed, and the arithmetic variants at minimum degree are classified.

Let A be the integral curved algebra over Z_2 with coordinates u,t, R=A/2, and V the span of the classes of h_1,...,h_m in R/(AS(R)+F_2), where AS(x)=x²+x. Write r=dim V. We seek a finite étale cover that admits a horizontal isomorphism between d and d+2dh_i for every i, even allowing rational gauges over B[1/2].

**Results.** Every nonempty finite étale repair has rank divisible by 2^r. The bound is attained. Every connected repair of rank 2^r has no extra horizontal constants, and there are exactly 2^r such repairs up to base isomorphism: the independent constant twists of a basis of V. These claims use a description of horizontal constants on *arbitrary* connected finite étale covers of the model, not just the explicitly constructed quadratic charts.

## 1. Horizontal constants on an arbitrary étale cover

Let B be a nonzero connected finite étale A-algebra, S=B/2. It is complete and flat with S connected and reduced (R is reduced and idempotents lift across a complete ideal). The naive Frobenius Φ_A on A lifts uniquely to B via formal étaleness, with mod-2 lift specified as Frobenius. Use the log complex obtained from the two base log differentials by extending the algebraic derivations uniquely over B. It is free on dlog u,dlog t.

For q=2^n, each element of B has a unique expansion
    f = Σ_(0≤a,b<q) u^a t^b Φ_B^n(f_(a,b)).
Mod 2 this follows from the relative Frobenius isomorphism for an étale morphism and the Laurent residue-class decomposition of R over its qth powers. The latter follows by grouping exponents mod q; fixed translations and multiplication or division of both exponents by q preserve the curved series conditions, with appropriate changes of cutoff constants. Lifting the mod-2 decomposition by successive approximation gives the expansion over B, and uniqueness follows by dividing by 2 and using completeness.

Let D_u,D_t be the two log derivatives. In the displayed decomposition D_u has component a f_(a,b)+q D_u f_(a,b), and likewise with b for D_t. If D_u f=D_t f=0 and a≠0, the equation implies f_(a,b) divisible by 2, because a has valuation less than n. Iterate after exact division by 2 to show f_(a,b)=0. The same applies when b≠0. Therefore a horizontal element belongs to Φ_B^n(B) for every n, so its reduction belongs to S_per=∩ S^(2^n).

This perfect core is a finite field. For s∈S_per, its multiplication characteristic polynomial on the finite locally free R-module S has all coefficients in ∩ R^(2^n)=F_2: multiplication by s is the 2^n-th power of multiplication by a root of s, and characteristic coefficients transform by the same power in characteristic two (a universal matrix identity). Thus s is algebraic over F_2. The reduced subalgebra F_2[s] of the connected ring S is a field, as otherwise it contributes a nontrivial idempotent. Every finite collection similarly generates a finite field k0. The degree [k0:F_2] is bounded by rank_R S: R⊗ k0 is connected, since an idempotent is in every Frobenius power and the only such curved series over k0 are constants. The map Spec S→Spec(R⊗k0) is finite étale (any map between finite étale R-schemes is finite étale) with nonempty image, hence surjective. Its rank formula gives the bound. Thus S_per=k is itself finite. Conversely any finite subfield lies in the perfect core. This argument needs no iterated Laurent field embedding.

The unramified constants W(k) inside B lift k uniquely by formal étaleness, and their differentials vanish. Every horizontal f has residue in k; subtract a constant lift, divide by 2, and repeat. Completeness gives exactly
    ker(d:B→Ω_B^1)=W(k).
In particular the constant field of B[1/2] for these derivations is W(k)[1/2].

## 2. Arbitrary gauges reduce to Artin–Schreier up to the actual constants

If g∈B[1/2] is a nonzero solution of dg=2g dh, multiply by a power of 2 so g∈B with nonzero reduction. Then g² exp(−4h) is a horizontal integral constant. Its mod-2 reduction is gbar²≠0 by reducedness. Since it belongs to W(k), it is a unit, and g is a unit. As gbar²∈k, reducedness and perfection give gbar∈k×. Divide g by a constant Teichmüller unit to make it principal. The previous logarithm image argument over B (log/2 modulo 2 is Y²+Y) now gives the equivalent condition
    hbar ∈ AS(S)+k.
Conversely this condition constructs a unit gauge by lifting Y and a constant and correcting the logarithm by the exponential on 4B. This proves the necessity of Artin–Schreier splitting without assuming a principal gauge or base-scalar constants.

## 3. The minimum, divisibility, and all equality cases

Under any finite extension l/F_2 of constants, the map
    R/(AS(R)+F_2) → (R⊗ l)/(AS(R⊗ l)+l)
is injective. To see this choose a representative h∈R, write its base extension as AS(y)+c, and extend l further by at most degree two to absorb c. If h=AS(y) in a finite field-base extension, a generator σ of its cyclic constant Galois group has AS(σy−y)=0. The extended base is connected, so σy−y is 0 or 1. In the second case the extension degree is even, and there is a scalar λ with σλ−λ=1 (the trace-zero test in a finite field). Thus y−λ descends to R; h is already AS-exact up to a base constant. This proves injectivity.

Choose basis representatives h_1,...,h_r after reindexing. If B repairs the gauges, pick l containing k and splitting all equations Y²+Y=c for c∈k and all embeddings of k. In each of the [k:F_2] factors of S⊗ l defined by the scalar embeddings, each of the chosen h_i now has an actual Artin–Schreier root. Consequently that factor maps to the connected multiquadratic torsor over R⊗l with equations Y_i²+Y_i=hbar_i. It is connected because independence of the characters follows from injectivity proved above; a proper subgroup of (Z/2)^r would annihilate a nonzero linear combination. Its rank is 2^r. The morphism from each factor to this torsor is finite étale and surjective (nonempty open and closed image), so the factor rank is divisible by 2^r. Each factor has rank rank_A(B)/[k:F_2], by base change from the R⊗k-algebra S over its connected base. Thus even [k:F_2]·2^r divides rank_A(B). For a possibly disconnected repair apply the argument to each component.

For the upper bound, tensor the r quadratic lifts from the preceding session, using any c_i∈{0,1} and equations
    Y_i²+Y_i=(exp(4(h_i−c_i))−1)/4.
The special fiber is geometrically connected by the same independence; the lift has rank 2^r. A gauge for any remaining h_j is obtained by multiplying basis gauges and a base gauge, since the difference of potentials has trivial class in V. For minimum connected rank, the stronger divisibility forces k=F_2. By the classification in §2, on this cover hbar_i is AS-exact up to some c_i∈F_2. The corresponding base quadratic torsor product maps from the special fiber, and the ranks agree, so this map is an isomorphism. The unique lifting of finite étale morphisms over the complete base gives the asserted equality classification on A. Different (c_i) give different covers: the kernel on base Artin–Schreier characters for a connected (Z/2)^r-torsor is precisely the r-dimensional span of its defining characters, and the independent basis modulo constants makes the spans for different twist tuples distinct.

The rank is controlled by independent obstruction *classes*, not by the number of different potentials, the number of terms in their expansions, or an auxiliary extension of constants. This also distinguishes a canonically defined geometric cover from its 2^r arithmetic twists of the same rank.

Background: [relative Frobenius for étale morphisms, Stacks Project](https://stacks.math.columbia.edu/tag/0EBS); [Artin–Schreier sequence, Stacks Project](https://stacks.math.columbia.edu/tag/0A3J). The full-étale-cover constants calculation is specific to the Laurent coefficient model.
