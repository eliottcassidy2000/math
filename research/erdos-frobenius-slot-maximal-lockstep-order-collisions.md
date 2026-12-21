# How large can a lockstep collision of ordinary tower orders get?

Use [Cauchy's slot inventory and group nonisomorphism theorem](cauchy-frobenius-slot-tower-isomorphism-inventory.md). Fix a power of two H, an odd u, field degree r=Hu, and choose tensor dimension d≥r. Consider seeds with empty (X+1)-primary component but at least one other component. All their towers take H strict steps, doubling at every step. Each nontrivial irreducible factor of Xᵘ−1 over F₂ has H+1 possible layer lengths. Distinct choices give nonisomorphic towers and different complete endpoints. Seeds with the same binary slot dimension have identical group orders at every rung. Call the maximum number of such seeds of one starting dimension C_H(u); this measures collision size, not cycle length or dynamical nontermination.

If m(u) is the number of nontrivial irreducible factors of Xᵘ−1, the inventory gives

    ((H+1)^m(u)−1)/(H(u−1)+1) ≤ C_H(u) ≤ (H+1)^m(u)

whenever nonempty seeds exist. This is just pigeonhole over the possible binary dimensions, preserving the entire order vector because the time to completion is fixed and the doublings are exact. Every collision endpoint has the same group order as the other endpoints in its class.

For each fixed H,

    log C_H(u) ≤ (1+o(1)) log(H+1) · u/log₂u   as odd u→∞,

and the bound is attained asymptotically along **u=2^m−1**, m→∞. In particular the fixed-length family with H=1 already contains subexponentially many distinct endpoints with the same sequence of just two group orders, and the same sharp logarithmic rate holds for any fixed length that is a power of two.

## Upper bound for the number of primaries

Put L=floor(log₂u − 2 log₂log₂u). The number of monic binary polynomials of degrees below L is <2^L, an upper bound for the small factors. All other factors have degree at least L and their degrees sum to at most u, so m(u)≤2^L+u/L=(1+o(1))u/log₂u. This does not need a factorization oracle or a special prime divisor of u.

## Sharp Mersenne rungs

For u=2^m−1, the roots of Xᵘ−1 are exactly the nonzero elements of F_(2^m), and the polynomial is squarefree. The degree-m elements are all but O(m 2^(m/2)) elements, by bounding the union of proper subfields. They split into Frobenius orbits of size m. Hence m(u)≥(2^m−O(m 2^(m/2)))/m=(1−o(1))u/log₂u. The dimension pigeonhole loses only O(log u) in the logarithm, negligible for fixed H. This uses Mersenne exponents as field degrees, without needing 2^m−1 to be prime.

For a tangible finite chart, freeze all lower-degree components at zero and use only the degree-m factors. If their number is n, the exact collision count at slot dimension m j is [x^j](1+x+⋯+x^H)^n, dropping j=0. At H=1 this is binomial; the central coefficient gives the largest lockstep class in that chart. The same-order invariants are therefore exactly a bounded digit-sum layer, not merely a repeated numerical order. No halting reduction or infinite ordinary tower is claimed.


## Simultaneously large collisions at every stopping depth

Combine this with [Neményi's every-depth equal-order bank](nemenyi-frobenius-slots-equal-order-every-tower-depth.md). Fix H≥2 and take u=2^m−1 with m tending to infinity through multiples of 6, m>3. Then Xᵘ−1 has at least one quadratic and one cubic binary irreducible factor, distinct from its degree-m pool. Let n be the number of degree-m factors. Choose j to maximize [x^j](1+x+⋯+x^H)^n; this coefficient is at least (H+1)^n/(Hn+1). For each h∈[0,H], fill the distinguished primary component to depth h, the degree-m pool to total layer length j, and the reserved quadratic and cubic components to lengths a,b with

    2a+3b=H+2−h,   0≤a,b≤H.

This representation exists: if H+2−h is even take b=0, if odd take b=1, and solve for a. All remaining primaries stay empty. The total initial dimension is H+2+mj, independent of h, while the first complete rung is H−h. Thus at **one common initial group order, every stopping depth 0…H simultaneously occurs with an asymptotically maximal family** of nonisomorphic seeds. For each fixed depth their full order profiles coincide and their endpoints are nonisomorphic. Endpoints from different depths have different orders; this construction does not identify them. The maximal logarithmic rate at every depth is the same as above, because reserving two low-degree factors does not change the degree-m asymptotic.
