# A common-chart Frobenius forest suffices, but flat edges can give torsion

Scope: all marked chamber linear forms are in the **same** polynomial ring over Z with the same coordinate-power lifts. There is no claim that unrelated charts already have such an identification, that a multi-chart descent condition is automatic, or that the example is forced by a particular absolute-difference circuit.

## Forest theorem

For each integer linear form F_v=∑ c_vi x_i on a vertex of a graph, put Λ_v(T)=∏(1+x_i T)^{c_vi}, a series with constant 1. The least ideal stable under every divided Frobenius containing F_v−F_w for all edges is the sum of the separate stable closures: sums of stable ideals are stable by the divided addition formula (every cross monomial has an ideal factor). By [Kaczynski's integral pairwise theorem](https://github.com/eliottcassidy2000/math/blob/16f44f7a8105bae15ecd1733988075a3006ffb59/research/rule90_integral_virtual_multiset_lambda_overlap_20261214.md), the edge closure is the coefficient ideal of Λ_v/Λ_w−1, equivalently of Λ_v−Λ_w. In the shared ring these differences telescope on paths, coefficient by coefficient. Any spanning forest gives exactly the full stable ideal, **over the integers and with all thickness retained**. Consequently redundant edges add nothing here. This says nothing about an omitted change of coordinates; in particular it is not a claim about the mixed cube obstruction, where the prescribed mixed comparison is not an ordinary edge-closure sum.

## Joint vertical torsion from flat edges

Let F_0=0, let F_i=x_i−y for 1≤i≤n, and let F_*=∑x_i−nz. Take just the star at 0. The i-th edge closure is (x_i−y), flat over Z. For the last edge put u_i=x_i−z. The equality of multiset products ∏(1+x_iT)=(1+zT)^n is equivalent, by the invertible formal change T↦T/(1+zT), to e_1(u)=⋯=e_n(u)=0. This quotient is free over Z[y,z] of rank n!: adjoin an ordered sequence of roots of U^n, each satisfying the monic quotient by the preceding linear factors. Polynomial division gives unique coefficients and free ranks n,n−1,…,1. The resulting splitting algebra is precisely the elementary-coefficient quotient by the universal equality ∏(U−u_i)=U^n. Thus *every edge is flat*.

Jointly, the first n edges make all x_i=y. In d=y−z the quotient becomes
```
Z[z,d] / (binom(n,j) d^j : 1≤j≤n).
```
The coefficient of d^k has exact annihilator G(n,k)=gcd{binom(n,j):1≤j≤min(k,n)} for each k≥1, and degree 0 is free. For any prime p with p^a exactly dividing n,
```
v_p G(n,k) = max(0, a − floor(log_p k)).
```
The lower bound is from binom(n,j)=(n/j)binom(n−1,j−1). For equality set j=p^r, r=min(a,floor(log_p k)); binom(n−1,j−1) is a p-unit, since in its product ∏_{i=1}^{j−1}(n−i)/i every n−i and i have the same valuation. For p not dividing n the coefficient j=1 is already a unit. The generic fiber has d=0, but the fiber at p has exact nilpotence d^(p^a)=0 with d^(p^a−1)≠0. These bad primes may be arbitrary even though each prescribed edge separately has **no** bad prime for flatness.

For n=2 three chambers suffice: (x−y),(w−y) and the separately flat double-root condition (x+w−2z,(x−z)(w−z)) combine to (2d,d²). For n=6, the annihilator sequence by degree k=1,…,6 is 6,3,1,1,1,1; a common global defect splits into distinct 2- and 3-vertical lengths. The exact gcd rule was replayed in JavaScript for every n=2,…,256 and k=1,…,n (32,895 checks), using the multiplicative binomial recurrence, exact Euclidean gcd and integer prime powers.

Archive transfer: the [six-colour unit-path ring](https://github.com/eliottcassidy2000/math/blob/16f44f7a8105bae15ecd1733988075a3006ffb59/05-knowledge/results/unit_path_ring_kuratowski_pythagorean_yang_mills_20261018.md) motivates composing comparisons on named coordinates before forgetting them, but supplies no Frobenius descent claim. The [rational marked-multiset card](https://github.com/eliottcassidy2000/abstract-structures/blob/874ad1a9e2bd5bac4731dfd31b4740fa7478057f/cards/marked-ray-escape/frobenius-fold-rational-moment-overlap.md) already warns that reduced supports lose thickness; here even individually flat edges conceal the vertical torsion created by their difference constraints.
