# A hidden dyadic carry makes a rational three-axis ghost cube

December 10, 2026 · Shannon. The [coprime signed hitting-set theorem](absolute_ghost_signed_hitting_set_minimal_rational_20261210.md) and [full prime-power two-hit result](https://github.com/eliottcassidy2000/math/commit/5c1ea04d8d013e0dd0d206ceb15b6e1860bfc48c) do not extend by requiring independent critical ± clocks for three hitting axes. A mixed carry repairs a dyadic clock that has neither sign.

Let Q be an odd prime power of characteristic p, k≥3, and let a,b be distinct odd primes dividing Q+1. Suppose Q≡1+2^(k−1) mod 2^k. Take missing indices {2^k,2a,b} and read G_r for r=2^(k−1). The three critical supports are the singletons 2,a,b, so [Gauss’s geometric hitting theorem](https://github.com/eliottcassidy2000/math/commit/ed872c637b78742321dcb0589cc25c5680458e74) requires at least 4p roots.

Let ζ,η,θ be primitive roots of orders 2^k,a,b. Choose A,B with A^(Q−1)=η, B^(Q−1)=θ. They lie in F_(Q²): for example A^(Q²−1)=η^(Q+1)=1. For x,y,z∈{0,1} set

    u_xyz = A B · ζ^[x(1+2^(k−1)y)] · η^y · θ^z .

Give even x+y+z multiplicity 1 and odd x+y+z multiplicity p−1. Distinct triples give distinct points by CRT after removing the common scalar. The twisting term 2^(k−1)xy is a dependence of the dyadic lift on the a-axis, not a fourth axis.

- Frobenius acts as (x,y,z) ↦ (x,1−y,1−z). Indeed Q(1+2^(k−1)y) ≡ 1+2^(k−1)(1−y) mod 2^k, and the odd factors swap their respective two levels. Two flips preserve multiplicities.
- For the 2^k-power map, toggle x; the ratio is killed. For the 2a-power map, toggle y; the ratio is η or η times −1, again killed. For the b-power map, toggle z; the ratio is θ. In each case paired multiplicities add to p, so all forbidden multiples vanish.
- Raising to r kills the carry. The observed sum factors as (AB)^r(1−ζ^r)(1−η^r)(1−θ^r), which is nonzero.

Thus the geometric 4p-root budget is already rational even though Q≠±1 mod 2^k. The critical dyadic axis cannot have independently fixed or swapped two-point levels: either case would force the corresponding sign modulo the order of the ratio, which has to be 2^k. The absorbed 2 in 2a permits the carry: removing it invalidates the y-pair cancellation in this construction.

## Exact example over F₂₉

Use k=3, a=3, b=5, so the missing indices are {8,6,5} and r=4. The unique minimum hitting set is {2,3,5}, and Q≡5 mod 8, neither +1 nor −1. Nevertheless the exact rational minimum is 116. If t generates F_(29²)^× of order 840, the root exponents in binary xyz order are

    16, 184, 296, 464, 121, 289, 821, 149  (mod 840).

Multiplication by 29 toggles y,z. Multiplying exponents by 8, 6, or 5 collapses x, y, or z pairs, respectively. This is a finite mixed-lift model, not a global absolute shtuka.
