# Collatz stopping times, Zsigmondy, and prime-power cycle obstructions

2026-12-09. This extends the [Euler/Collatz packet hierarchy](../collatz_euler_packet_hierarchy_20261209/README.md) and the [Zsigmondy-wheel synthesis](https://github.com/eliottcassidy2000/math/commit/86376c6dce3b2fdcffb672d3eada11cac227ee59). It excludes an infinite family of positive Collatz cycle words, not all cycles or divergent trajectories.

## 1. An exact primitive divisor transfer

Use the shortcut map: odd n goes to (3n+1)/2, even n to n/2. The maximal initial odd run is m=v₂(n+1), since the odd step acts on n+1 by ×3/2. From n=a·2^m−1 with a odd, the first even term is a·3^m−1; the next odd term is its odd part.

In particular, set a=1:
\[
2^m-1 \longrightarrow 3^m-1 \longrightarrow R_m=\operatorname{oddpart}(3^m-1).
\]
The first arrow contracts the maximal odd run, the second contracts the maximal even run. The even run length is 1 if m is odd and 2+v₂(m) if m is even, by elementary lifting of the exponent. Bang–[Zsigmondy](https://zenodo.org/records/2131326) applied to (3,1) gives a primitive, necessarily odd prime divisor of R_m for every m>2. The exceptional m=2 has R₂=1; also R₁=1. In fact gcd(R_m,R_n)=R_gcd(m,n), by Euclid's algorithm for differences of powers followed by removing powers of two. Thus every R_m for m>2 is distinct from its predecessors, without a size comparison.

At m=6 the two sides transfer the same prime in different roles: 7 is old at 2^6−1 because ord₇(2)=3, but fresh at 3^6−1 because ord₇(3)=6. The block path is 63 → 728 → 91=7·13; 13 is old (ord₁₃(3)=3). The fresh prime is guaranteed along this marked one-parameter family, not along repeated iterations on an arbitrary Collatz orbit. The general cofactor a changes, breaking the divisibility-sequence hypothesis.

## 2. A necessary congruence for every cyclic word

Write a hypothetical positive cycle as successive maximal packets O^{m_i}E^{j_i}, with both exponents positive. At each odd-run start put z_i=n_i+1. The usual packet equation (cf. [Simons–de Weger](https://math.deweger.net/papers/%5B35%5DSidW-3n%2B1-ActaArith%5B2005%5D.pdf)) becomes
\[
 z_{i+1}=(3/2)^{m_i}2^{-j_i}z_i+(1-2^{-j_i}).
\]
Let M=Σm_i, J=Σj_i, D=2^d−1 where d divides every j_i. Modulo D the additive parts vanish and the even step powers become 1. Reading the entire cycle from any of its starts gives
\[
 \frac{D}{\gcd(D,2^{M+J}-3^M)}\mid z_i\quad\hbox{for every }i.
\]
Call that quotient Q. A primitive prime p of 2^d−1 contributes whenever ord_p(3/2) does not divide M (and p=3 always contributes with its full valuation). Primitivity of 2 alone does not answer the question about 3/2. At d=6 this gives 9|z_i universally, and 63|z_i if 6∤M, because 3/2≡5 mod 7 has order 6. The factors 9 and 7 do real work despite neither prime being new on the Mersenne side.

The condition can be fed into the real gap estimate. Since v₂(z_i)=m_i and Q is odd, z_i≥Q·2^{m_i}. Put c_i=1−2^{-j_i}. Multiplication of the packet equations yields
\[
 0<(M+J)\log 2-M\log3
 =\sum_i-\log(1-c_{i-1}/z_i)
 <\sum_i\frac1{Q\,2^{m_i}-1}.
\]
So one can test a prescribed word for a *prime-sensitive* real growth gap without expanding its entire affine intercept. This is only a necessary condition.

## 3. The resonant primes: identity slope does not mean identity return

For an odd p other than 3, suppose a common divisor o of the odd packet lengths and a common divisor d of the even gap lengths give (3/2)^o≡2^d≡1 mod p^h. Take
\[
 \alpha=\bigl((3/2)^o-1\bigr)/p^h,\qquad
 \beta=(2^d-1)/p^h
\]
in the p-adic integers, read modulo p^h. Every packet is identity mod p^h. Modulo p^{2h}, write m_i=o a_i, j_i=d b_i; its difference from identity is
\[
 p^h((\alpha a_i-\beta b_i)z+\beta b_i).
\]
Such first-order corrections add since products are multiples of p^{2h}. If A=M/o and B=J/d, every fixed point must solve
\[
 (\alpha A-\beta B)z+\beta B\equiv0\pmod {p^h}.
\]
This is a linear congruence with the usual divisibility criterion. In particular, a return with identity slope and a nonzero translation has no fixed point at all. The earlier Q sieve only exploited *nonidentity* slopes. These are complementary cases.

At 7, (3/2)^6≡1+4·7 and 2^6≡1+2·7 mod 49. More generally let s≥1 and require every packet and gap length divisible by 6·7^{s−1}. In mod 7^{s+1} the normalized coefficients are still 4 and 2: raising (1+c·7) to the power 7^{s−1} multiplies the first displacement by 7^{s−1}. With totals A and B in those units the whole return is
\[
 z\longmapsto z+7^s((4A-2B)z+2B)\pmod{7^{s+1}}.
\]
Consequently **B≡2A mod 7 and 7∤A is impossible for a cycle**, for any number of packets and any arrangement. The real balance test does not imply this exclusion: take A≡1 and B≡2 mod 7. Irrationality of log₂(3/2) (unique prime factorization) and density of its rotation modulo 1 give 0<B−A log₂(3/2)<η for arbitrarily small η and arbitrarily large A, even on those two residue classes. Thus candidate real slopes can approach one from the correct side while all the corresponding words fail the prime-power return equation. In this illustration no assertion is made that they pass every other known bound.

The characteristic obstruction needs synchronization of packet lengths. A proof of the full conjecture would need a way to obtain usable phase constraints for mixed lengths and rule out the zero-drift case; it would additionally need an argument against divergence. Zsigmondy supplies multiplicative orders, not the missing phase control on the affine intercept.

## 4. The polynomial comparison: why a fresh cofactor is available there

The orbit of f(x)=x²−1 from 2 is not an extraction of the Mersenne sequence. The square-then-subtract recurrence only agrees with squaring the exponent when applied *before* subtracting one. Its exact two-step law is f²(x)=x²(x²−2). If an odd prime has appeared, the orbit alternates 0 and −1 modulo that prime from the point of appearance onward. Therefore every odd prime of x²−2 is fresh when appending f²(x): modulo an old odd prime the cofactor would be −2 or −1. The cofactor has an odd prime for odd x≥3 or even x≥4 (in the latter case v₂(x²−2)=1). For the starting orbit 2,3,8,63,3968,…, 8 reuses the seed prime 2; 63 reuses 3 but introduces 7 in this *polynomial* orbit. The 63 exception belongs to the Mersenne orbit, not here. Hence with the seed counted only 8 lacks a new prime; excluding the seed 8 introduces 2. The check clarifies that “new” is relative to the list being followed.

For comparison f(x)=x²+1 started at 0 does have a fresh prime at every step n≥2. If p first divides a_d=f^d(0), return to 0 mod p occurs exactly at multiples of d. Also f^d(t)=a_d+t²G(t) for integer polynomial G, so at those multiples the valuation is exactly v_p(a_d), inductively. If a_n had no fresh prime it would divide ∏_{d|n,d<n}a_d; but a_n>∏_{1≤i<n}a_i by squaring growth and induction starting at a₂=2. This is a critical-orbit argument, not an application of the difference-of-powers theorem. See [Ingram–Silverman](https://arxiv.org/abs/0707.2505) for broader arithmetic-dynamics context.

The exact replay checks the modular affine computation on 52,000 inputs across eight 7-adic levels. The proof does not depend on the finite replay.
