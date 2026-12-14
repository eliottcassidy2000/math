# All-prime local lattice aliases can require arbitrarily many named returns

The [sharp 144-point comparison](https://github.com/eliottcassidy2000/math/blob/4ebc3fda818ebfdfdf8fbcc23b2f7eb3773a9878/research/artin_integral_all_prime_permutation_gluing_sharp_144_20261214.md) uses two rank-two primary factors. Let G=∏_{i=1}^s E_i, where s≥2 and E_i=F_(p_i)^(r_i), the p_i are distinct primes, and every r_i≥2. There are actual equal-sized G-sets with isomorphic permutation lattices over every Z_l, equivariantly isometric real permutation spaces, and isomorphic restrictions as sets on every proper subgroup, but with different global fixed counts. The exact least common size **under the proper-subgroup agreement requirement** is

    2^(s−1) ∏_i [p_i ∏_{j=1}^{r_i−1}(1+p_i^j)].

The primitive pair has fixed-count difference ∏_i p_i and agrees on every tuple with fewer than max_i r_i named returns. At that arity one can distinguish it. This does not assert the least size under the local-lattice hypothesis alone when the proper-mark argument for the rank-two two-factor case does not apply.

## Local relation for one primary factor

For E=F_p^r and H of codimension h, place signed multiplicity

    a_H = (p / p^h) (−1)^h p^(h(h−1)/2)

on the orbit E/H. This is integral: its p-exponent is zero for h=1,2 and nonnegative at every h. The subgroup Möbius identity (equivalently the finite Gaussian binomial product) makes its mark zero at every proper subgroup and p at E. Its orbit polynomial is

    W(t) = (p−t) ∏_{j=0}^{r−2}(1−p^j t).

Each coefficient alternates in sign, and the positive size and negative size are both W(−p)/2=p∏_{j=1}^{r−1}(1+p^j). The multiplicity on each codimension-one subgroup is −1, so this virtual relation is primitive.

We also need an integral comparison away from p, not just character equality. In R[E] when p is invertible in R, write e_H for averaging over H. The idempotents e_E and e_L−e_E, for all hyperplanes L, are orthogonal and sum to 1. Indeed e_L e_L'=e_E for L≠L', and counting hyperplanes through zero and a nonzero vector gives the sum identity. On R[E/H], each e_L−e_E term vanishes unless H⊆L. When H⊆L it is the standard augmentation summand of R[E/L], identified by the averaging coset embedding of R[E/L]. The e_E term is one trivial copy on every orbit. Both signs have the same number of trivial copies because W(1)=0. For each L, the difference in multiplicities of the standard summand is the same by symmetry; it is zero, since the dimensions agree, and each such summand has dimension p−1. This proves a genuine comparison over each Z_l for l≠p, using sums of identical direct summands, and over R.

## Tensor and keep the named return arity

Externally multiply the primitive signed relations and take its positive and negative parts. Each transitive G-orbit is a product of transitive primary orbits, and no subgroup labels coincide between different choices of primary labels. Hence there is no hidden cancellation. Every subgroup of G splits into the product of its Sylow intersections, by the pairwise coprime orders. All proper subgroup marks are zero by the primary formula, and the full mark is ∏p_i. The restrictions to proper subgroups are isomorphic because within each such subgroup all marks agree. Half the total absolute dimension gives the displayed size.

At any prime l there is some i with p_i≠l. Its local primary module comparison exchanges its two signs. Tensor with the other permutation modules and match the direct summands of the overall positive and negative parts by flipping just that factor. This gives the asserted isomorphism over Z_l. Over R an equivariant module isomorphism can be made orthogonal by the polar decomposition, as in the 144-point comparison.

A tuple generates G if and only if its primary projections span every E_i. This needs max r_i elements and is attainable by taking named spanning lists in parallel, padding the shorter lists with zeros. Any smaller joint return test sees only a proper subgroup and is blind, while a generating tuple sees exactly the stated difference.

## Sharpness with all proper marks supplied

The table of subgroup marks on transitive sets is triangular and has nonzero diagonal. Thus any signed difference with all proper marks zero is a rational multiple of the constructed product. One coefficient of the product is ±1 (use a hyperplane in every factor), so an integral signed difference must be an integer multiple. Nonzero multiples already carry at least the stated positive mass on either side, and common orbits only add to it. This proves exact minimality under the stated proper-mark hypothesis.

For example G=F₂³×F₃³ has an alias on 2160 points per side, with six missed fixed points and agreement on every pair of named returns; three returns suffice. This is a finite arithmetic model of why preserving all local lattices and all low-arity viewpoints can still lose a joint mark. It does not construct an absolute shtuka.
