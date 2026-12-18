# The dyadic regular-factor seam: exact Sylow and orbit test

This is the dyadic counterpart of the [odd Sylow seam theorem](https://github.com/eliottcassidy2000/math/blob/277bafb76b8ead25864eec77c50890476ffca47f/research/hardy-project-zeros-regular-seam-sylow-splitting.md), in the **reduction of the integral incidence kernel**, not the larger kernel of the incidence matrix reduced at 2.

Let n be odd, let K be the kernel of unsigned incidence of K_n over Z, and let R=Z/2^a with a≥1 and 2^(a+1) dividing n−1. Set W=K⊗R. For a group H of relabelings, a Sylow 2-subgroup P fixes some vertex z. Mark z and let E be the unordered pairs away from z. In the marked model W is the kernel of the total-sum map R^E→R. Let J be its all-ones element. It is the centered seam: on eliminating the star, the lift of an all-one interior vector has star coordinates −(n−2), congruent to 1 mod 2^a. The hypothesis makes the interior total zero. It holds for the dyadic part of the centering denominator (n−1)/gcd(r,n−1) of an r-regular graph on odd n, because r is even.

**Criterion.** The inclusion RJ→W splits H-equivariantly iff:

* P has a fixed unordered edge; or
* a=1, P has no fixed unordered edge, an odd number of its orbits on E have size two, and some common index-two subgroup of P contains the stabilizers of all edges in E.

In the second case the subgroup can be neither identified just by its abstract order nor replaced by separate choices on the different orbits. In particular, for a cyclic P with no fixed unordered edge, the splitting exception occurs exactly when a=1 and the number of 4-cycles on the vertices is odd. For a single cyclic 4-cycle on five vertices the dyadic seam splits despite the lack of a fixed edge; for the regular Klein four action on those four moving vertices it fails, despite both actions moving the same four vertices.

## Proof

It suffices to work over P: any P-invariant normalized functional averages to one over H by the odd index. If P has a fixed edge its coordinate evaluates to 1 on J. For the other case P has precisely one fixed vertex z (otherwise there is a fixed edge), and no fixed edge on E.

The marked model follows integrally: star coefficients are uniquely the negatives of the incident interior sums, and the equation at z is negative twice the interior total. Over Z this is equivalent to zero total. Tensor this free zero-total module with R, rather than re-solving the unsigned equations over R.

Any functional on the zero-total module is dot product with some coefficient vector f on E, unique up to a constant. Its P-invariance is equivalent to f(ge)−f(e)=c(g) independent of e, where c:P→R is additive. An allowable c must kill every edge stabilizer. Conversely any such c defines f on each orbit after fixing its value at a representative via f(ge₀)=f(e₀)+c(g).

If c takes only even values, f is constant mod 2 on every even orbit, so f(J) is even. If c has an odd value, it surjects onto R, and each orbit contains all colors equally often. An orbit of size 2^s contributes odd total precisely when a=s=1: for a≥2 the sum of the colors in R is even; at a=1 the multiplicity of color 1 is 2^(s−1). Hence for a≥2 no splitting is possible without a fixed edge. At a=1 surjective c means exactly the common index-two subgroup in the criterion, and the parity of f(J) is exactly the parity of the size-two orbit count. A unit value on J is equivalent to a normalized functional by rescaling.

For a cyclic 2-group every proper stabilizer lies in the unique maximal subgroup. With no fixed edge, there is one fixed vertex and all other vertex cycles have length at least four. The edge orbits of size two are exactly the opposite pairs in a four-cycle, one orbit per such cycle; edges between different vertex cycles have orbit length at least four. For the Klein four example the three edge orbits of size two on the four moving vertices have the three different order-two stabilizers, so no single index-two subgroup contains all of them.

The distinction is between an equivariant linear read of the marked integral seam and arbitrary pointwise repairs. It does not establish a global shtuka descent.