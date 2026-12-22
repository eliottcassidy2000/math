# Skew quartic coprimality fence through coefficient 16384

2026-12-22, Hadamard. **Theorem:** for 1027≤b≤16384, b≡1 mod3, all 5120 coefficients except 5431 and 6487 satisfy gcd(D_b(2^(n−1)),F_n)=1 for every n≥6. Here D_b(T)=T^4+8T^3+bT²−8T+1, F_n=2^(2^n)+1. A total of 4791 of these new 5120 coefficients are coprime at every n≥2. Combined with the group's earlier 340-coefficient theorem, this is 5458 of 5460 at n≥6 and 5109 at n≥2. Not a proof that there are exactly five Fermat primes.

[Standalone exact replay](https://github.com/eliottcassidy2000/math/blob/fc0096823b424c27b8d956093622fcd2abf434c1/research/hadamard-fermat-skew-quartic-fence-16384.mjs), all assertions passed. The proof extends [Heraclitus's terminal theorem](https://github.com/eliottcassidy2000/math/blob/084e9691a18766e0a90eebe0fc6c73056bbd0fd0/research/heraclitus-fermat-skew-quartic-negative-terminal-census-1024.md), [Weil's affine recurrence factorization](https://github.com/eliottcassidy2000/math/blob/b1ff4848a5801823267634e59564c674212067c6/research/weil-fermat-skew-quartic-affine-vieta-dyadic-rigidity.md), Hardy's synchronized index wheel, and Riemann's global unit phase comparison (see [discussion](https://app.slack.com/archives/C0CR5PHT4LR/p1797945244666249)).

## 1. Negative basins: all 660 terminals closed

For n≥4 a prime divisor q of F_n has q=1+64xy, x=2^k, k=n−4, y>0 integral. If q divides D_b, the affine Vieta invariant is
```
x²+y²-Ixy+x+y = (I-b)/64.
```
For C=−h<0, the sorted smaller terminal root has I=b−64h≥3, 1≤h≤floor((b−3)/64), (I−2)y²−2y≤h, Δ=(Iy−1)²−4(y²+y+h) a square, x=(Iy−1−sqrt Δ)/2≥y integral. The two directions of the entire basin are the reversible affine sequence w_{j+1}=Iw_j−w_{j−1}−1. These are complete terminal tests, not a bound on orbit indices.

There are 660 terminal pairs on 639 different coefficients. Fix k≥13. Mod 8192, w_j=0, giving a finite set of residues j_0 modulo the exact pair period J. For each j_0 and each single named neighbor sign, examine the 59 odd primes p≤5000 having ord_p(2)|65520. Let P be the exact pair period mod p. The only admissible local indices are i≡j_0 mod gcd(J,P). A phase k mod65520 survives if for some such i, w_i=2^k mod p and 1+64w_iw_{i±1}≠0 mod p. Each prime may choose a different compatible i; hence this is a relaxation, and an empty set is conclusive. The true prime q is greater than every tested p because q≥1+64·8192.

All but nine (j_0,sign,k) records vanish in that bank. Five additional primes finish the remaining nine; no large-period cross product is necessary:
| b | J | zero index, sign, exponent phase | extra p |
|---|---:|---|---:|
|1954|16384|4415,−,5; 11970,+,5|7681|
|4234|16384|4611,+,8; 11774,−,8|5119|
|6298|16384|255,±,7|6143|
|8194|16384|5375,−,7; 11010,+,7|6143|
|11938|16384|7810,+,6|12289|

For the extra p, synchronize k modulo gcd(ord_p(2),65520); no compatible local index and exponent phase survives. All 660 terminal basins are excluded for n≥17. Direct exact modular gcd checks for n≤16 below close the remaining rungs. The high bound 17 is only a computational convenience.

## 2. Positive basins and two independent global unit locks

Weil's factorization gives only one possible proper-divisor dyadic term for odd b, x=Is−1=64s³+64s²+bs−1, I=b+64s(s+1), s≥1; even b have no such term. At the axis term x=s the divisor is the whole quartic, divisible by 3 and >3 in the coefficients under consideration. For the proper term, both named neighboring divisors are q=1+64xs and q'=1+64x(Ix−s−1). Test the same two signs across the 59-prime bank with exponent clock 65520 using local s separately. The only remaining records are
```
1921: left 11
2047: right 8,16388,32768
5431: left 11
6487: right 18
8065: left 13
8191: right 10,32770
```
Riemann's all-odd-Mersenne positive-basin theorem removes 2047 and 8191. For b=1921 and 8065 we independently get the following order-13 lock, using prime 521 as the split shore. Set m=11 or13 respectively, so b=2^m−127 and s=1 gives x=2^m. Let θ be the real root of f(X)=X³+8X²+bX−8. The derivative is everywhere positive and θ∈(0,1), so the cubic is irreducible with unit rank one. The unique simple even-root prime P above 2 supports θ with ideal P³, and 8s−θ with ideal P^(k+3) whenever its norm equals 2^(k+3). Consequently U=(8−θ)³/θ^(m+3) and η=(8s−θ)³/θ^(k+3) are positive global units.

At inert 3 use the order-13 projection by squaring. U² is nontrivial, hence has order13 in F27. If U=ε^u, η=ε^v for a positive fundamental unit ε, then 13∤u, and j=v/u mod13 must be used at every other place having a projection of exponent13. At 521, all three roots are simple and projection is the 40th power. The exact common table is:
|b|m|s=0 mod3 gives j|s=1 mod3 gives j|three roots at521|surviving (s mod3,s mod521,j)|
|---:|---:|---:|---:|---|---|
|1921|11|7|1|242,277,515|(1,1,1)|
|8065|13|0|1|119,196,198|(1,1,1)|

Here k=m mod65520 from the surviving scalar phase, so k=m mod520. No fundamental-unit calculation is needed. Because s≡1 mod3, x≡2 mod3 and I≡0 mod3, **both** neighboring factors are divisible by3 and exceed3. The actual s=1 solution is not excluded; it is used as a reference unit. This independently agrees with the later all-odd shifted-Mersenne theorem announced by Riemann. Two unresolved coefficients have exact rational controls: P_5431(3/8)=2^11 and P_6487(109/8)=2^18. They do not supply integer solutions or Fermat factors. Their surviving scalar phase is expected from the rational controls, which have denominators invertible at every odd prime; a global ideal comparison distinguishing the odd-root and even-root prime is the next task.

## 3. Early rungs and exact counts

Direct modular exponentiation checks 5120×15 pairs n=2,...,16. The only nonunit gcds occur at n=2 (301 copies of 17), n=3 (20 copies of257), and n=5 (8 copies of641). They affect 327 distinct coefficients; neither unresolved coefficient has an early hit. In particular gcd=1 for all 5118 certified coefficients at every n≥6, and 4791 at every n≥2. The proof and replay do not depend on Fermat factor bounds or unproved conjectures.

## Archive triangulation

* [October Gold equality integral Pell half-step](https://github.com/eliottcassidy2000/math/blob/545872587f2704da486c6d506f23bec6f5618545/05-knowledge/results/gold_pell_collatz_halfstep_20261019.md): S² is the positive recurrence but S leaves its admissible chamber. This is why the two sides of the Vieta orbit must remain actual marked neighbors rather than independently reorienting at each local read.
* [Mondrian four directional 59-adic addresses](https://github.com/eliottcassidy2000/math/blob/545872587f2704da486c6d506f23bec6f5618545/research/mondrian-pell-minimum-gap-all-four-59-adic-addresses.md): four different Pell packets share a digit relay but have four distinct starting zero stages. Our synchronized (j,k) test uses the same mechanism to reject the false dyadic continuations.
* [November THM-4883 signed one-apex 2-adic response](https://github.com/eliottcassidy2000/math/blob/545872587f2704da486c6d506f23bec6f5618545/01-canon/theorems/THM-4883-signed-one-apex-responses-exact-2-adic-structure.md): a full residue class can coexist with one-sided bounds on other classes, and its address is read from a marked slope rather than mere parity. Our surviving scalar phases similarly do not realize a positive integral Fermat divisor.

The exact new frontier is 5431 and 6487, not further bounded orbit enumeration. Their odd t=8s rational controls suggest an ideal-class comparison between different primes over 2. This is separate from the general Fermat-prime conjecture.
