# Two or three returns recover the inversion quotient at a nonunit slope

Use [Kaczynski's invariant logarithmic chart](https://github.com/eliottcassidy2000/math/blob/682bdb00cd2b6d396cae7f74a7ccd1630ba9bcbf/research/fermat-normalized-volume-power-read-exact-inversion-quotient.md). Assume p≥7, p∤d, and write x=log m, e=v_p(x)≥1, y=x², z=y/p^(2e). The present read is y^d A(y), where A/2^B = cosh(x/2)^B (sinh(x/2)/(x/2))^(2d). Fix its exact nonzero value. Each possible residue z is a nonzero square with one Hensel lift, since d is a unit and the correction to the unit leading monomial is divisible by p. A delay r=2^ℓ reports R_r=A(r²y)/A(y). Selecting z selects the inverse pair, never the sign of x.

**Transition theorem.** Put a=(2d+3B)/24. If v_p(a)=2e, delays ℓ=1,2 jointly recover the inversion quotient at normalized digit 4e+1. Below this digit all delayed ratios agree across branches, even with arbitrarily many returns. Either of these two delays may fail on its own at the threshold, and both can fail on the same present fiber. If v_p(a)>2e and p≡3 mod4, delay ℓ=1 alone gives the quotient at that digit, as in [Euler's pure quadratic repair](https://github.com/eliottcassidy2000/math/blob/3292e7b2d8750b019621445b6e22e01a6d51b773/research/fermat-even-volume-second-slope-repairs-singular-first-slope.md).

**Uniform theorem.** For p≥11, delays ℓ=1,2,3 always suffice at normalized digit 6e+1, even if a is arbitrarily divisible by p or zero. This also handles opposite square residues z and −z when the quadratic read cannot distinguish them. This is an upper bound, not a claim that all three lags are necessary.

## Proof

Write F=log(A/2^B). The coefficients at y, y², y³ obtained by expanding the logarithms of the two hyperbolic factors are
```
a=(2d+3B)/24,    c=−(2d+15B)/2880,    g=(2d+63B)/181440.
```
When p|a, substitution B≡−2d/3 shows c≡d/360 mod p, a unit at p≥7, and g≡−d/4536 mod p, a unit at p≥11. Coefficients of A/2^B in degree j have valuation ≥−floor(2j/(p−1)) by the factorial bound on the original even series and their products. On y∈p^(2e)Z_p the tail from degree three vanishes mod p^(4e+1) at p≥7 and the tail from degree four vanishes mod p^(6e+1) at p≥11. The same truncation works for F by expanding log(1+v) with v=A/2^B−1 of valuation at least 2e; the term v^k/k has valuation at least 2ek−v_p(k), so its tail meets the corresponding error bound. Denominators in the relevant lower-degree terms are units. These statements also hold at r²y.

Thus for q=r² with q−1 a unit, in the equality case v_p(a)=2e the first useful digit is
```
log(R_r)/((q−1)p^(4e)) mod p = (a/p^(2e))z + c(1+q)z² .
```
The rows q=4,16 differ by 12c in the second coefficient, a unit. Their difference gives z²; substitution gives z. Below digit 4e+1 the ratios agree by the same congruence even when q−1 is not a unit. For p=7,e=1,d=3,B=145 the possible residues on a single present fiber are 1,2,4 (fix the scaled cubic residue equal to 1). Here a/49≡3,c≡1. The delay with q=4 ties 1 and 4, the one with q=16 ties 2 and 4, and the output pairs are distinct. When the linear term vanishes instead, c(1+4) is a unit and z↦z² is injective on square residues at p≡3 mod4.

At p≥11 the three q=4,16,64 are distinct and none equals 1 mod p. Since log R_r=F(qy)−F(y), invert the three rows (q−1,q²−1,q³−1). Divide rows by q−1 and use column differences to obtain a Vandermonde matrix. This recovers ay,cy²,gy³ modulo p^(6e+1). If p|a, the last two terms give z² and z³ mod p; divide them to read z. If a is a unit, the first lag already suffices by the starting result.

## Comparisons

[Shannon's sparse delay bank](https://github.com/eliottcassidy2000/math/blob/15b427c9d92642c308381c5379ef2dda4bdf7a80/research/fermat-sparse-analytic-delay-bank-exact-root-quotient-and-smith-tariff.md) treats general sparse marked exponents; here the exact coefficients of the concrete volume family give a transition and a uniform small bank. Archive draws: the [Satake moment matrix](https://github.com/eliottcassidy2000/abstract-structures/blob/main/tracks/ramanujan-local-gram.md) supplied the Vandermonde move; [tournament field/precision tags](https://github.com/eliottcassidy2000/math/commit/17de71918c94054127340635a40dd78aac56e5e9) distinguish an additional read from additional digits; [ordered prime overlap](https://github.com/eliottcassidy2000/math/commit/1612d4d845f9293f51aba11befd50cae6551d0ab) preserves named transports. No global orientation witness is asserted.
