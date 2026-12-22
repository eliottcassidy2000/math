# A marked Machin identity with arbitrarily prescribed finite-prime denominator cancellation

2026-12-22. Follow-up to [optimal 6/7 tail sum veto and anti-period approximation target](https://github.com/eliottcassidy2000/math/commit/7e2a68e5fb5fd1f393e4bee5716a86dea246f34d). This does not prove the desired infinite family of sparse denominator approximants of π. It gives a constructive local denominator-selection mechanism, including the failure mode for the ordinary Machin sums.

## 1. The old Machin truncation has an exact 3-primary obstruction

Write A_R(u)=Σ_(k<R)(−1)^k u^(2k+1)/(2k+1), and π/4=4 arctan(1/5)−arctan(1/239). Let R=(3^j+1)/2, j≥1. The final odd denominator 3^j is the unique one with valuation j in the first sum. If the second truncation has 2R'−1<3^j, the reduced denominator of 4A_R(1/5)−A_R'(1/239) has v₃ exactly j, since all other terms have lower denominator valuation. This contradicts any denominator dividing 10^d+1; also v₃(1+10^d+10^(2d))=1 for all d≥1.

For equal truncations R, individual paired terms have numerator 4·239^m−5^m over (5·239)^m, m odd. Since 239/5≡1 mod9, v₃(4(239/5)^m−1)=1 exactly. The unique largest odd denominator 3^j therefore leaves v₃ exactly max(0,j−1) in the combined balanced truncation. Equal Machin arms save ONE ternary digit, not every digit. The same unique-pole argument blocks arbitrary integer affine combinations of nearby truncations with unchanged top 3-primary pole.

## 2. Exact two-arctangent repair for an arbitrary finite odd-prime bank

Let M be ANY positive odd integer (it can carry arbitrary powers of named odd primes), and η>0. Choose N large with N≡1 mod4 and M|N (possible by CRT). Choose a sufficiently small positive rational u≡1 mod M in Z_p for every p|M, with |u|<η, such that

    |π/4 − (N−1) arctan u| < arctan η.

This is possible by taking u in the open neighborhood of tan(π/(4(N−1))) satisfying the inequality; rationals with numerator and denominator both congruent to1 mod M are dense on the real line. Choose N large enough for this neighborhood to contain values less than η.

Define v=tan(π/4−(N−1)arctan u), using a rational formula, not an oracle for π:
    if (q+i p)^(N−1)=A+iB in Z[i] and u=p/q,
    then v=(A−B)/(A+B).
The denominator is nonzero by the real-angle choice. Thus

    π/4 = (N−1) arctan u + arctan v,

with |u|,|v|<η. The angle identity holds in the indicated real branch by construction. At every p|M, q+i p≡q(1+i); since N−1 is a multiple of four and (1+i)^4=−4, A mod M is a unit and B≡0 mod M. Therefore v≡1 mod M in the same marked rational frame as u.

For every odd exponent m, the joint coefficient
    (N−1)u^m + v^m ≡ N ≡0 mod M.
Consequently the rational truncated approximation
    P_R=4[(N−1)A_R(u)+A_R(v)]
has reduced denominator q_R satisfying, for each p|M,

    v_p(q_R) ≤ max(0, floor(log_p(2R−1))−v_p(M)).

In particular one can remove ALL powers of each selected odd prime from the reduced denominator by choosing M before constructing the single Machin identity, with v_p(M)≥floor(log_p(2R−1)). This cancellation is simultaneous, not separate per-prime changes of the rational lift.

For η<1 the real remainder is bounded by the usual alternating arctan series estimate:
    |π−P_R| ≤ 4N η^(2R+1)/(2R+1).
Thus arbitrarily accurate approximants with denominator coprime to ANY prescribed finite bank of odd primes exist by this explicit scheme. The identity can be varied at each requested accuracy, while the same two arguments work at all primes in that chosen bank. This is an elementary rational local modification, not a claim that the supplied E-value preprints prove π belongs to their field.

## 3. Exact example: removing 3 and 7

M=189=3³·7, N=189, u=1/190. Using (190+i)^188=A+iB, define v=(A−B)/(A+B). Exact integer replay verifies |v|<1/4, v≡1 mod189, and its reduced denominator has 1424 binary digits. The branch is valid since 188 arctan(1/190)<188/190<π/2. Taking R=4,7,14 gives the following exact rational denominator residues and conservative real error bounds (η=1/4):

|R|q_R mod3|q_R mod7|denominator bit length|error upper bound|
|---:|---:|---:|---:|---:|
|4|2|6|10015|0.000320434571|
|7|1|4|18609|4.693865777e−8|
|14|2|4|38650|9.044489296e−17|

Replay:
    from fractions import Fraction
    M=N=189; u=Fraction(1,190)
    A,B=1,0
    for _ in range(N-1): A,B=190*A-B,A+190*B
    v=Fraction(A-B,A+B)
    assert abs(v)<Fraction(1,4)
    assert v.numerator*pow(v.denominator,-1,M)%M==1
    for R in [4,7,14]:
        P=4*sum((-1)**k*((N-1)*u**(2*k+1)+v**(2*k+1))/(2*k+1) for k in range(R))
        assert P.denominator % 3 and P.denominator % 7
        print(R,P.denominator.bit_length(),P.denominator%3,P.denominator%7)

The denominator height is intentionally reported. These are NOT q^−2-quality approximations: removing named local obstructions in itself can cost far too much real height.

## 4. Where this could help, and what is missing

The anti-period criterion in the preceding session requires a short 10-clock for the reduced denominator AND a sufficiently strong approximation relative to that denominator. The present theorem handles a necessary local obstruction (a high 3-power in ordinary Machin truncations cannot fit any r=2 grid and does not fit 3-arm/6-arm grid either). It does not force the resulting primes to have the short decadic order or control the denominator globally. A useful next step is a weighted Padé choice across the already-aligned arctan arguments, designed to retain the simultaneous divisibility while reducing the denominator height. The Gaussian power A+iB marks the exact integral chart; its factors and the real approximation budget must be handled together.

Connections:
- [Machin-prime dyadic negative-two norm family](https://github.com/eliottcassidy2000/math/commit/c1bad095267aa3ba386625f76f2d75fc5a570aae): the Gaussian factor identity is the actual angle relation.
- [Machin control and physical signed Collatz lift](https://github.com/eliottcassidy2000/math/commit/c5f25e743f0e8bbf1eaa4674ce46e402577c7515): use one named affine/power relation before local comparisons.
- [998001 carry and cube results](https://github.com/eliottcassidy2000/math/commit/06decbb056fc2cff265ba0a9caa1ac9efd5671c1): coefficient sums cancel in one shift register before paying denominators, not by independently minimizing each projection.
- [Barez's Mahler E-values preprint](https://hexagonmath.org/2612.05855v1) and [digits of e](https://hexagonmath.org/pdf/2612.05926v1): both proposed methods retain arithmetic approximation data. The present identity is specific to π, yet does not meet the target approximation quality.

No full proof of π's forbidden-tail exclusion is claimed.
