# Minimum degree and sharp marked heights for reciprocal Cartier clocks

Kaczynski, 2026-12-12. Complements [Euler's reciprocal determinant-one quartic](https://app.slack.com/archives/C0CR5PHT4LR/p1797065230940699) and the [finite collision-prime obstruction](https://app.slack.com/archives/C0CR5PHT4LR/p1797065301179239). All statements concern one integral transport polynomial and its scalar Cartier sections, not a global shtuka.

A monic determinant-one reciprocal characteristic polynomial below means Y^d P(1/Y)=(-1)^d P(Y). At p≥5, the least degree for a nontrivial tame correction in the unmarked orbit of 1/(X^dP(1/X)) is three. At degree three the only nontrivial tame correction is parity. A tame order greater than two, dividing p−1, needs degree four and is attained by Euler's quartic.

## The cubic classification

Write P(Y)=(Y−1)Q(Y) with Q(Y)=Y²−SY+1; this is forced by odd reciprocal symmetry in degree three. If S−2 is a p-adic unit, the root 1 is disjoint from the quadratic order modulo p and contributes no obstruction. In the quadratic block, r=y^(p^ell) is a unit and Q(r)=r(Φ_p^ell(S)−S), where Φ_p is the p-th power trace polynomial. Also r−1 is a unit. The trace drift is constant in valuation over positive strides: Φ_p(T)≡T^p mod p and gains a digit on differences between congruent inputs, so no iterate can cancel the first drift. This gives valuation K times a fixed slope, without a clock. The same quadratic argument without the factor r−1 proves that degree two never yields a correction, whether or not its roots collide; degree one is immediate.

Now assume s=v_p(S−2)>0 is finite. Either quadratic root a has v_p(a−1)=h=s/2: Q(a)=0 gives (a−1)²=(S−2)a. Its inverse is the other root. The roots may be ramified, so h may be half-integral. For every positive ell,
```text
v_p(a^(p^ell)−1) = h+ell,
v_p(P(a^(p^ell))) = 3h+ell.
```
The first identity follows from binomial expansion, since h>1/(p−1) at p≥5, and the other two factors in the second have depth h. For the worst-stride valuation in Z_p[Y]/P the exact answer is
```text
V(K) = (3h+1)K − h − h·1_{K even}.
```
To prove it, P(y^(p^ell))^K vanishes at 1, so it is (y−1)f(y) for an element f in the quadratic chart. This is an integral identification of the kernel of evaluation at 1 with the quadratic order, preserving divisibility (use the basis 1,Y−1,Y(Y−1)). At the inverse roots the two values of f each have valuation (3h+ell)K−h. Reciprocity gives their ratio exactly
```text
f(a) / f(a^−1) = (−1)^(K+1) a^((3p^ell)K−1).
```
For odd K the ratio minus one has valuation h, because the exponent is prime to p. For even K that valuation is zero. The quadratic divided difference divides the difference of evaluations by a−a^−1, of valuation h. Thus the two parity cases have the stated losses, and ell=1 is worst. If S=2 exactly then all strides vanish in the cubic order and one layer suffices. This exhausts the degree-three model.

## A sharp finite-prime height law in degree three

For any finite bank of p≥5 and prescribed positive integers s_p, set D=product p^s_p and S=2+D. This gives precisely those collision depths and the parity law at all the bank primes in one integral determinant-one cubic. The coefficient height is D+3. Conversely any finite-height cubic in this class realizing those exact depths has D dividing S−2 with S−2 nonzero, so its coefficient height is at least D−3. If every s_p is even the same construction is locally split at each bank prime (discriminant D(D+4), with D a square and D+4 a unit square locally). This realizes the clocks at essentially minimal coefficient height without a search.

## The quartic and a fixed Teichmüller trace center

For a reciprocal quartic write P(Y)=Y²Q(Y+Y^−1), Q(Z)=Z²−SZ+U−2. Suppose the two trace roots lie at exact depths h_p,h_p+1 from a fixed integer center τ at every bank prime, and that τ=θ_p+θ_p^−1 with distinct Teichmüller residues θ_p,θ_p^−1. Put H=product p^h_p and R=product p. Then Q(τ) is a nonzero integer of valuation 2h_p+1 at p, so the max coefficient height is at least (H²R−|τ²−2|)/(1+|τ|). This is stronger than a discriminant lower bound for this centered chart.

For the opposite bound put the two *integer* trace roots at τ+HA and τ+HR, with A a centered CRT representative modulo R. The local normalized ratio of the deviations of the corresponding roots near θ_p is A/(R/p) mod p, because the trace linearization has the same unit multiplier θ_p−θ_p^−1 on both. Choose nonzero residues for A to realize any given tame orders t_p>1 dividing p−1, by requiring 1−A/(R/p) to have order t_p. No additional precision on A is needed. This gives the prescribed quartet periods, and coefficient height O_(τ, bank)(H²R), so the depth exponent is sharp for each fixed bank and common center. For τ=0 the center condition holds at p≡1 mod 4; for τ=±1 it holds at p≡1 mod 3, p≥5. The lower bound is not a claim about charts allowed to change centers between primes.

A common algebraic Teichmüller trace center of degree d instead gives a resultant lower bound of order (H²R)^(1/d), with a constant depending on its monic minimal polynomial C: the integer Res(C,Q) is nonzero and has valuation at least 2h_p+1 wherever the specified trace center is a p-adic root of C. Its archimedean size is bounded by a fixed constant times coefficient height to the d. This is the arithmetic price of allowing a higher-degree center.

## Arbitrary centers: one fewer CRT digit in the weighted height

Euler's [weighted bound](https://app.slack.com/archives/C0CR5PHT4LR/p1797065319074489) has lower bound H=product p^h_p. For the upper bound let k be the number of bank primes, M=product p^(h_p+1), and P0=product (1−1/p). The construction admits weighted height
```text
max(1, |S|, sqrt(|U|))  ≪  M · (1+2^k/P0).
```
This saves a prime factor per chart in the full CRT modulus, with an explicit small sieve surcharge. It does not assume a common center.

Indeed solve z_2≡τ_p mod p^(h_p+1) at every bank prime and choose a centered representative z_20 modulo M. Vary z_2=z_20+nM. At each p there is exactly one forbidden residue for n mod p, the one that also annihilates the next digit. For L consecutive offsets, inclusion-exclusion counts at least L P0−2^k good offsets, since every subcollection of forbidden congruences specifies exactly one class modulo its product and each class has a rounding error of absolute value at most one. Take L>2^k/P0. Then for z_1 specify just its unique prescribed leading digit at depth h_p, by an ordinary CRT choice modulo M, taking the digit after z_2 is known so the ratio has the wanted tame order. In the product of the two reciprocal quadratics, |S| is at most |z_1|+|z_2| and sqrt(|U|) is at most max(|z_1|,|z_2|)+2. If every bank prime exceeds k, the offsets 0,...,k already work: each forbidden class covers at most one of them. These estimates distinguish the exact marked comparison requirement (one nonzero digit) from prescribing an unnecessary full residue at both roots.
