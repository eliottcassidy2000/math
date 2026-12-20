# An effective moving-quotient bound for the three-factor Fermat fringe

Let M=2^n and F_n=2^M+1. Suppose F_n=(1+aB)(1+bB)(1+cB), with 1<a≤b≤c, B=2^r, and r the minimum depth v₂(D−1) of the three blocks. For r≥64 there is the effective bound
```
3M − 14r > r/2 − 9,   equivalently   29r < 6M + 18.
```
Blocks may be composite and factors may repeat. In particular the gap from the old slope 3M/14 grows linearly in depth. The [previous fringe argument](https://github.com/eliottcassidy2000/math/blob/main/research/heraclitus-fermat-multiple-deep-factors-bounded-fringe.md) excluded a bounded gap ineffectively by fixing one quotient and using the subspace theorem. The new argument pins an integer built out of *both* small quotients, allowing those quotients to vary.

## Exact integer comparison

Put D=3M−14r and suppose 0≤D≤r/2−9. The nonnegative lower bound on D is the earlier elementary bound for r≥12. Write d=M−4r=(2r+D)/3 and T=2^(D/3). The same elementary product estimates give a,b,c≥B^(1/3)/2 (indeed their cubes exceed (5/6)B), a+b+c=jB with j a positive integer, c≥B/3, and abc<B^(5/3)T. Hence a,b≤6B^(1/3)T. For each i=a,b the exact quotient
```
Q_i=(i^4+2^d)/(iB+1)
```
is a positive integer, by reducing F_n modulo the corresponding factor. Define ε=T B^(−2/3). We have
```
1 ≤ jB/c ≤ 1+36ε,
0 ≤ 2^d/i^4 ≤ 16ε,
0 < η_i=1/(iB) ≤ 2 B^(−4/3) ≤ 2ε.
```
The bound on η holds for c as well. From the actual product and cancellation of its constant term,
```
Π(1+η_i)^−1 ≤ abc/(B^(5/3)T) < 1,
```
where the product runs over a,b,c. Therefore
```
j³ Q_a Q_b / 2^D
 = (jB/c)^3 [abc/(B^(5/3)T)]^3
      × [(1+2^d/a^4)(1+2^d/b^4)] / [(1+η_a)(1+η_b)].
```
It lies between (1+2ε)^−11 and (1+36ε)^3(1+16ε)^2. For 0≤ε≤1/1024 the lower expression is at least 1−22ε, and the upper expression is at most 1+512ε: bound it by (1+36ε)^5 and use the derivative bound 180(1+36/1024)^4<512. Here ε≤2^(−r/2−3). Consequently the distance between the integers j³Q_aQ_b and 2^D is at most 512·2^D·ε≤1/8. They must be exactly equal.

## Both moving quotients cannot be binary powers

Choose the smaller of Q_a,Q_b, of the form 2^u with u≤D/2, and its coefficient i. Because u<d and
```
i^4=2^u(iB+1)−2^d,
```
we have 4|u and i=2^(u/4)t with t odd. The case t=1 would give a proper factor of the form 1+2^s, excluded by the doubling order 2s modulo 1+2^s and the fact that M is dyadic. For t>1, the identity t^4−1=iB−2^(d−u) gives v₂(t^4−1)=d−u, as r>d−u. Exactly one of t−1,t+1 has that valuation minus two. Hence
```
i ≥ t ≥ 2^(d−u−2)−1 > 6·2^((r+D)/3).
```
For the last inequality, (d−u−2)−(r+D)/3 = r/3−u−2 ≥ r/12+5/2, using D≤r/2−9. This contradicts the upper bound for both small coefficients.

The result is unconditional and elementary, but only restricts depth in a factorization already having three blocks. It does not establish any factorization, say anything new about the two-block case, or settle whether any later Fermat number is prime.
