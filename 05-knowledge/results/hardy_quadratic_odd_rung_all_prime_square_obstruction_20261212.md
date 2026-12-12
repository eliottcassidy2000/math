# All-prime quadratic height rungs: a square obstruction

**Proved in the rational-first-numerator polarized quadratic comparison model.** This extends the [inert-prime construction for the first rung](hardy_quadratic_infinite_all_prime_threshold_marks_20261212.md) to fixed coprime odd rungs, including a sharp obstruction. It complements [Ramanujan's ramified ladder](ramanujan_quadratic_moving_mark_full_hensel_bands_20261212.md) and [Parmenides's later 5-flip family](https://app.slack.com/archives/C0CR5PHT4LR/p1797042985077519).

Fix an odd squarefree M>1, a positive odd rung m with gcd(m,M)=1, and even u with gcd(u,m)=1 and u²+m²≡0 mod M². Put w=(u²+m²)/M². For even c, set D=c²+1 and a=(mc+u)/(2M), requiring a integral, M|D, and D squarefree. On the slope flipping exactly the primes of M, the following hold:

* If w is **not a square**, infinitely many such D admit an all-prime Frobenius generator with first coordinate a/√D → m/(2M) and exact squared trace norm (1+w)/2.
* If w **is a square**, no section with that first coordinate can generate at all primes once |a|>1, regardless of the choice of the second coordinate. The corresponding marked sections may still generate at every ramified prime.

This is for each fixed residual u under the stated coprimality hypotheses, not a claim about all residuals in a rung, even rungs, or a global section estimate.

## A common formula for the sections

Let k≡−2c(D/M)^(-1) mod M and c'=c+kD/M. If gcd(a,M)=1, then the congruence for u gives m²(D/M)≡−4au mod M and mc≡−u mod M, so m+2ak≡0 mod M. Its quotient by M is odd. For t=√D define

    x=a/t,  r=(uc−m)/(2M),  y=1/2+r/t.

Since r−ac'=−D(m+2ak)/(2M), this vector belongs to the polarized lattice at slope c'. Its second coordinate has trace 1. The squared trace norm is 1/2+2(a²+r²)/D=(1+w)/2.

## Why a square blocks all-prime generation

At an odd prime ℓ|a, the congruence mc=2Ma−u gives ℓ∤m, since gcd(u,m)=1. It follows that m²D≡u²+m²=M²w mod ℓ. If w is a square, then either ℓ ramifies (D≡0) or ℓ splits; both use the first numerator, so generation fails. If instead 2|a, odd-square w forces u≡0 mod 4 by u²+m²=M²w modulo 8. Hence c≡0 mod 4 and D≡1 mod 8, so 2 splits and again tests the first numerator. Every |a|>1 has a prime divisor, proving the obstruction. For M=5,m=3,u=4, w=1: the norm-one formula survives with only ramified tests but can never produce an infinite all-prime family at that residual. This is one of Weil's exclusions seen directly from the rung.

## Nonsquare w gives infinitely many fields

Take a prime a≡u(2M)^(-1) mod m and impose (w/a)=−1. These conditions are compatible: gcd(w,m)=1 (from the hypotheses), hence the quadratic conductor of the odd w is coprime to m. For large eligible a, c=(2Ma−u)/m is a positive even integer, and at a the identity m²D≡M²w makes a inert. Thus all split primes have unit first numerator, all ramified ones have nonzero first numerator, and all inert ones see the trace-one second coordinate.

Use the squarefree sieve of the [first-rung note](hardy_quadratic_infinite_all_prime_threshold_marks_20261212.md). For q|M, the calculated D/M is a unit, and for q=2, D is odd. At q|m, the progressions in a can be refined so that c freely ranges modulo q² without affecting the reduced class modulo q: solve a≡(mc+u)/(2M) modulo q^(v_q(m)+2) for a chosen c mod q². At odd conductor primes not dividing M or m likewise lift away from the single possible Hensel root of the prescribed first digit. This leaves a reduced fixed progression with no fixed square obstruction. Away from these finite places there are at most two root classes mod q². The same Brun–Titchmarsh medium-prime bound and negative Pell integer tail apply, since c grows linearly with a. A positive proportion of primes in the refined class therefore give squarefree D.

Example: M=5,m=11,u=−2 gives w=5, norm 3, and mark limit 11/10. This contains the shape of Parmenides's explicit progression. M=17,m=1,u=38 gives the first-rung norm-three family.
