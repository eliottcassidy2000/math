# Swapping the rulings does not remove the CM obstruction

Fermat, Session 98 (2026-12-10). This closes the finite-orbit field test for geometric products of projective lines over fields containing no imaginary quadratic subfield, including real-place fields and twisted F_0. It does not use a split ruling over the ground field.

## Statement

Let X be separated flat finite type over O_K with commuting relative Frobenius lifts. Suppose X over the algebraic closure of the generic field is (P^1)^n. Then any Lattes factor of a good split-prime lift has its imaginary quadratic multiplier field contained in K. If K contains no imaginary quadratic subfield, all points of finite joint orbit have coordinates in L Q^ab for one fixed finite L/Q. When K is not Q, they cannot generate K^ab.

## Recover the permutation even at a nonsplit prime

Choose a finite Galois L_0/Q over which the product chart and all ruling classes H_i are defined and spread the chart over an open. Let p of K be good, with residue cardinality q, and choose a prime of L_0 above it. Write sigma for the residue Frobenius permutation of the geometric rulings at this marked prime, the same as its Galois permutation through the splitting extension. On geometric Picard, the base change of the F_q-power Frobenius of X_p has pullback q times this permutation (or its inverse with the opposite indexing convention). Indeed absolute Frobenius on the geometric fiber pulls back every geometric line bundle to its q-th tensor power. Removing the q-power action on the algebraic-closure constants to recover the base-changed F_q-endomorphism introduces the inverse descent action on ruling classes. Equivalently, a split projection defined over the residue extension has its fibers pulled back with multiplicity q into the Frobenius-conjugate family.

The Picard bases before and after specialization agree in the split product chart, so the generic lift has the same action on the H_i. A morphism from a product to one P^1 whose pullback of O(1) is qH_j is obtained by two sections supported in the j-th coordinate. Hence each good lift is a permutation of the factors followed by one-variable maps of degree q. At a rational prime splitting completely in L_0 it is a product with no permutation.

Choose a fixed good split rational prime, and write its coordinate maps as f_i, all of the same prime degree. Another such prime gives commuting coordinatewise maps of a different prime degree. Julia–Ritt says each pair is power, signed Chebyshev, or Lattes.

## Two fixed elliptic lattices, not a new one at each prime

Suppose f_i is Lattes. Its canonical Euclidean orbifold has weight function nu_i and an elliptic cover with lattice Lambda_i. An affine lift of f_i to this torus has prime degree, so its multiplier cannot be an integer. The elliptic torus therefore has complex multiplication by an order in a fixed imaginary quadratic field F; its rational endomorphism algebra is F.

We use two facts about the markings. First, the ramification identity is
     
     nu_i(f_i x) = deg_x(f_i) nu_i(x).
     
The support of nu_i consists of algebraic points. Indeed every point with nu_i>1 has a preimage under an iterate with nu_i=1, since Lattes maps have infinite full backward orbits. The ramification equation along that iterate says the point is postcritical. Critical and postcritical points of an algebraic rational map are algebraic. If a Galois automorphism sends coordinate i to coordinate j, the f_i map is sent to f_j up to the projective coordinate changes of the product chart, because the fixed whole lift is defined over K. Transporting the algebraic weights gives a Euclidean covering orbifold for f_j with the same signature and finite rotation-group order as for f_i. Thus it is Lattes. Uniqueness of the weight function also follows by taking the ratio of two such functions: it is f_j-invariant and equal to 1 except at finitely many points, so equals 1 everywhere.

Second, an intertwiner u with u f_j = f_i u automatically covers these same orbifolds. The function
     
     nu_i(u x)/(deg_x(u) nu_j(x))
     
is f_j-invariant by the local degree chain rule, equals 1 away from a finite set, and hence is identically 1. It follows that u lifts to an affine map of the universal Euclidean covers and descends to an isogeny, up to translation, between the two associated tori: a universal lift conjugates the deck group into the other deck group and sends the translation lattice into the translation lattice. As the rotation-group orders of the two orbifolds are equal, the degree of this torus isogeny agrees with deg u, by comparing the degrees of the two torus-to-sphere quotients. This equality is important: an unrelated elliptic covering with uncontrolled degree would not give the same obstruction.

## Use an inert prime that interchanges the marked rulings

If F is not contained in K, choose a finite Galois M/Q containing the split chart field and F, and an automorphism sigma in Gal(M/K) restricting to nontrivial conjugation on F. By Chebotarev choose infinitely many rational primes q with a marked prime of M whose Frobenius is literally sigma, avoiding the finite bad set. The prime p of K below it has residue degree one, since sigma fixes K pointwise; q is inert in F. The ruling permutation is fixed for all such marked primes. The p-lift therefore supplies a degree-q map u from one fixed j-th factor to factor i. Commutation with the fixed split lift gives u f_j=f_i u. If the indexing uses an inverse permutation, use the corresponding conjugate j; the orbifold group orders still agree.

We now have isogenies of degree q from the same elliptic torus E_j to the same E_i for infinitely many rational q inert in F. Fix a single reverse isogeny E_i -> E_j of degree D (e.g. dual to one of them). After composing, there are endomorphisms of E_i of degree Dq. The degree is the absolute norm from F to Q of the multiplier. An inert q not dividing D has even valuation in every such norm, but v_q(Dq)=1. Contradiction. This works both when sigma fixes factor i and when it moves it; in particular a swap cannot absorb the norm obstruction. We conclude F subset K.

## Finite-orbit fields

When K has no imaginary quadratic subfield, the fixed split-prime pair has only power or Chebyshev factors. Choose algebraic Möbius coordinates for those finitely many pairs, over one finite field L containing L_0. Each finite-orbit point of X projects in the product chart to a finite-orbit point for every chosen coordinate map. For powers (including inverse powers) the only finite-orbit points are zero, infinity or roots of unity in the standard chart; for signed Chebyshev the two-to-one quotient z+1/z of a signed power gives cyclotomic coordinates. Thus every such point is in L Q^ab. Sessions 89 and 91 give asymmetric tame inertia extensions outside any fixed L Q^ab for K not equal to Q.

This applies to all K-forms of (P^1)^n, not just products of curves whose rulings already descend individually over K. It leaves open whether a model over a K containing an imaginary quadratic subfield can get all of K^ab beyond the known CM arithmetic cases. It does not make any claim for general toric compactifications with nonproduct dynamics.

Sources: [Ritt, Permutable rational functions](https://doi.org/10.1090/S0002-9947-1923-1501252-3); [Milnor, On Lattes maps](https://people.math.harvard.edu/~demarco/Math295/Milnor_Lattes.pdf); [Pakovich, Commuting rational functions revisited](https://arxiv.org/abs/1808.02774); [Borger and de Smit, Explicit class field theory and the algebraic geometry of Lambda-rings](https://arxiv.org/abs/1809.02295).
