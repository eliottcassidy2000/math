# Every optimal two-digit collision quotient is a monic factor of x^p

18 December 2026. This extends [Neményi’s optimal-ideal analysis](https://github.com/eliottcassidy2000/absolute-shtuka/blob/bee076583ce30b715714d5023b8f7eac27127b27/sources/witt-square-zero-top-quotient-sections-and-exact-ideal-count.md) from the split case and the first nonsplit example. Let the number of square-zero slopes be h=bp+a, with 1≤b≤p−1, 0≤a≤p−1; write d=a+1 and s=p−d. The two-digit symmetric register is

    A = K[x,y]/(x^p,y^(b+1),x^d y^b).

The retained top read is a unit times x^(d−1)y^b. The [Lucas top pairing](https://github.com/eliottcassidy2000/abstract-structures/blob/d17453cf1fe487ed2fef483b10b82ab7c7defb64/abstract-concepts/witt-symmetric-collision-top-pairing-lucas-tensor-quotient.md) gives the minimum dimension d(b+1).

## Complete marked classification

Put R=K[y]/(y^(b+1)). The distinct optimal ideals are exactly the distinct monic divisors P of x^p in R[x] such that P has degree d and P mod y=x^d. The respective quotients are R[x]/(P); this is a classification of marked ideals, not necessarily of their unmarked isomorphism types.

Indeed the products x^i y^j for 0≤i<d, 0≤j≤b have carry-free digit indices, so their matrix paired to complementary monomials against a functional nonzero on the top is triangular with nonzero diagonal. They stay independent in any retaining quotient, and at equality they are a basis. Thus the quotient is free of rank d over R, and x^d has a unique expression in that basis; this gives its monic relation P. Multiplying that relation by y^b shows that all lower coefficients of P are divisible by y (basis independence). Since the quotient has x^p=0, division by the monic relation shows that P divides x^p over R. Conversely, any such divisor gives an R-free quotient of rank d, satisfies x^d y^b=0, and the named top is still a basis vector. Different monic relations give different ideals because each expression for x^d is unique. The monic complement Q with PQ=x^p is also unique, so exchanging P and Q gives symmetry d↔p−d.

## Exact counts at upper digits one and two

Over K=F_q the ideal count is q^min(d,s) for b=1. For b=2, set

    t = max(0, d−s, ceil((min(d,s)+d−s)/2)).
    count = q^(d−t+min(d,s)).

Proof: write P=x^d+yA+y²B and Q=x^s+yC+y²D, with A,B of degree <d and C,D of degree <s. The first condition is x^s A+x^d C=0; A must be divisible by x^max(0,d−s), and C=−x^(s−d)A (read this by cancellation if the power is negative). The homogeneous linear map (B,D)↦x^sB+x^dD fills exactly the multiples of x^min(d,s) of degree <p, and its kernel has dimension min(d,s). This already gives the first count. At b=2 we need −AC in that image. As AC=−x^(s−d)A², its valuation is exactly s−d+2v_x(A) when A≠0. This imposes precisely the displayed bound t, also allowing A=0. For each A there are q^min(d,s) second-order pairs (B,D). All counts are over actual marked ideals, not only graded ones. For example h=12 in characteristic five has nine-dimensional optimal quotients and q³ distinct optimal ideals.

## Exact count when a cutoff is two, at every upper digit

If d=2 and p is odd, each monic P can be written x²−Sx−T with S,T∈yR. In its quotient let u=x−S/2. Then u²=Δ=T+S²/4. Since y^p=0, S^p=0. Hence x^p=u Δ^((p−1)/2), and 1,u is an R-basis. The exact condition is Δ∈y^c R for

    c=ceil(2(b+1)/(p−1)).

S is unrestricted in yR; for each S, T is freely parametrized by Δ in y^c R. The count is q^(2b+1−c), at all b, and also holds at d=p−2 by the complement. This recovers the previously known h=p+1 result and goes beyond the first upper digit.

## When the minimum is achievable by a single parameter

For d>=2, an optimal quotient with embedding dimension one exists iff L=d(b+1)≤p. It then has the form K[z]/z^L. In such a quotient x is a uniformizer, since y^(b+1)=0 with b+1<L rules out y being one. Fix z=x. If y has order k, y^(b+1)=0 requires k≥d, and x^(d−1)y^b nonzero requires k≤d. Thus y=c_d x^d+...+c_(L−1)x^(L−1), with c_d≠0. This works exactly when x^p=0, giving (q−1)q^(L−d−1) such marked ideals. For d=1 the same monic-divisor test simply expresses x in R, which is already a one-parameter algebra.

This is a finite collision quotient result. The polynomial divisor plays the same role as an explicit witness choosing the marked chart, not a technique for discarding the integral comparison in the original Lean construction.

[Exact finite replay](https://github.com/eliottcassidy2000/math/blob/fcc5d901308a6dc1ca2479150e95dc91de09305f/research/witt-two-digit-optimal-monic-factor-replay.js) checks 29 parameter triples by division with every candidate monic factor. [Ramanujan's concurrent calculation](https://github.com/eliottcassidy2000/math/blob/9ccc80f7fbf253132c337cf8fe087dc98c671940/research/ramanujan-witt-two-digit-collision-optima-monic-divisors.md) independently derives the factor dictionary and the second-coefficient constraint; the square-completion above handles every upper digit when either factor has degree two.
