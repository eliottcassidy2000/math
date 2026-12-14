# One generic augmentation rank recovers the joint fixed count

The [radical filtration read](https://github.com/eliottcassidy2000/math/blob/7ea33f3ad9dc2ebec6e794d7db51b4050fa0d172/research/grassmann_circuit_radical_filtration_restores_fixed_return_count_20261214.md) recovers the entire orbit-size census of an elementary abelian p-group. If only its jointly fixed points are needed, there is a single-rank alternative over a finite extension of the same characteristic. It keeps a generic linear combination of the marked increments, not their full product.

Let G have rank d and ordered generators g_1,...,g_d. In E=F_(p^d) choose an F_p-basis a_1,...,a_d. On the scalar-extended permutation module E[X] form U=Σ_i a_i(g_i−1). Then

    |X^G| = |X| − p/(p−1) rank_E(U).

More strongly, on every orbit that is not a fixed point the Jordan blocks of U are all of size p; a fixed point contributes one block of size one. Thus all its positive power ranks are determined by this first rank and do not give the finer orbit-size census.

## One nonzero tangent direction makes the whole orbit free

On an orbit of size p^r with r>0, its module is the regular algebra of the quotient, written as E[z_1,...,z_r]/(z_1^p,...,z_r^p). The linear part of g_i−1 is the coordinate vector of its image in that quotient, with coefficients in F_p. Therefore U has nonzero linear part: a nonzero row of the quotient matrix cannot annihilate the independent a_i. Also U^p=0 because all summands lie in the variable ideal in characteristic p. Complete its linear part to a basis by choosing r−1 other linear forms. Substituting U and those forms for the r generators defines an algebra endomorphism of the truncated algebra. It is invertible: its map on the associated graded variable filtration is an invertible linear substitution, hence invertible on every layer. In these new coordinates, multiplication by U has rank (p−1)p^(r−1) and free p-step strings. On fixed orbits U is zero. Adding the ranks proves the formula.

## Exact price of a universal choice of linear probe

The extension degree d is necessary if one fixed choice of coefficients is to make the same formula hold for *every* finite G-set. Over an extension of degree below d, the coefficients satisfy a nonzero F_p-linear relation v·a=0. Take the single orbit of the rank-one quotient determined by v. The element U then lies in the square of the variable ideal of E[z]/z^p, so its rank is at most p−2 rather than p−1. This orbit has no fixed points and gives a counterexample.

For a specified action a smaller extension can suffice: coefficients define the F_p-linear map v↦v·a, and the tangent requirement is that its kernel not contain the entire annihilator H^⊥ for any nontrivial orbit G/H. Independent basis coefficients give the uniform version without first computing the orbit stabilizers.

In the binary two-plane example with total dimension 651, the one generic rank over F_8 is 316 versus 308: the read gives 19 versus 35 fixed points. This does not replace the filtration if orbit sizes beyond one matter, or if the marked stabilizers are the goal. It is a finite scalar extension of the characteristic-p read, not an absolute shtuka construction.
