# Almost all targets have five distinct tetrahedra on the marked FCC sheet

**Theorem.** Write T(t)=(t³−t)/6 for a centered index. For every ε>0 all but O_ε(X^(37/42+ε)) targets N≤X are sums of five distinct positive tetrahedral numbers with centered indices
```
(t₁,t₂,t₃,t₄) ≡ (1,1,3,7) mod 8,       t₅ ≡ 0 mod 6.
```
The first four lie on the [marked FCC quartet](https://github.com/eliottcassidy2000/math/blob/47991ab868b535d08156dc3bdf81390ca7f06b13/research/littlewood-pollock-fcc-quartet-two-local-gates.md): the center A=(t₁+t₂+t₃+t₄)/4 is odd, and the three inverse deviations (t₁+tⱼ)/2−A, j=2,3,4, have parities even, odd, odd. Permuting the deviation coordinates gives the named sheet. In particular the four *usual* indices are even. This adapts [Shannon's odd-usual-index density-one argument](https://github.com/eliottcassidy2000/math/blob/193fe42ffee06e150b5f73afa6997d2d6d77362a/research/shannon-pollock-density-one-odd-index-five-tetrahedra.md), with a different parity restriction and a narrower major-arc integral. It is not a proof of the universal conjecture.

## Circle setup and uniform local factors

On Y≤N≤2Y set P=ceil((3Y)^(1/3)), K=3N, and take uⱼ in [1,P]. Define Gⱼ(u)=3T(8u+rⱼ) for r=(1,1,3,7), and G₅(u)=3T(6u)=108u³−3u. These are integer polynomials with leading coefficients cⱼ equal to 256,256,256,256,108. Set e(t)=exp(2πit), Fⱼ(α)=Σ_{1≤u≤P}e(αGⱼ(u)), and Sⱼ(q,a)=Σ_{u mod q}e(aGⱼ(u)/q). The representation count is the K-th coefficient of ∏Fⱼ.

At 2, G₅ permutes every 2-power; the local density is 1. For odd r, (Gⱼ(u)−Gⱼ(0))/8 is a polynomial with odd derivative and reduces to u mod 2, so Sⱼ(2^k,a)=0 for k>3 at primitive a. At 3, the first four Gⱼ are identically zero mod 3 and their derivatives are units; every one is uniform over the multiples of 3 modulo higher powers. The density for K=3N is 3, and the primitive sums from the first four vanish at 3^k for k≥2. The same vanishing for G₅ follows from G₅/3=36u³−u.

At every p≥5, fix u₅=0 to get a unit derivative −3. The first four images coincide mod p by a bijective affine reparametrization, and each contains at least ceil(p/3) residues. Its fourfold sum is the whole field by Cauchy–Davenport. Hence the local density is at least p^(-4). The [classical additive Weil estimate](https://www.math.uci.edu/~dwan/IndexChar.pdf) gives |Sⱼ(p,a)|≤2√p. At p^k, k≥2, split at u=b+p^ceil(k/2)v; the inner sum vanishes unless Gⱼ'(b)=0 modulo p^floor(k/2). Each of its at most two roots mod p is simple, so |Sⱼ(p^k,a)|≤2p^ceil(k/2).

Let A_q(K)=Σ_{(a,q)=1}e(−aK/q)∏ⱼ(Sⱼ(q,a)/q). CRT makes it multiplicative. The estimates above give Σ_q q^(1/8)|A_q(K)|≪1 uniformly (at p the weighted first term is O(p^(−11/8)); at p³ it is O(p^(−13/8)), and higher powers decay geometrically). Each large-prime Euler factor is 1+O(p^(−3/2)), and every small-prime factor has the uniform positive lower bound just shown. Thus the singular series is uniformly bounded below.

## Major arcs with a denominator-dependent width

Put Q=P^(5/7−η) for small η>0, and take disjoint arcs with q≤Q and |β|=|α−a/q|≤Q/(qP³). Write B=P³|β|. By summing each progression against its integral,
```
Fⱼ(α)= q^(−1) Sⱼ(q,a) vⱼ(β) + O(Q),
vⱼ(β)=∫₀ᴾ e(cⱼ β t³) dt,
|vⱼ(β)| ≪ P(1+B)^(−1/3).
```
Here the progression error is O(q(1+B)) and replacing lower polynomial terms costs O(B). Both are O(Q). The cubic integral estimate follows by rescaling and integration by parts.

To control the five-factor replacement, let b(q) majorize each |Sⱼ(q,a)/q|: take a multiplicative bound with b(p)=2p^(-1/2), b(p^k)=2p^(-floor(k/2)) for p≥5,k≥2, and bounded finite support at 2 and 3 as above. The following Rankin bounds are immediate by summing Euler products; the exponent can be increased by any fixed ε>0:
```
sum_{q≤Q} q b(q)^4 ≪_ε Q^ε,
sum_{q≤Q} q b(q)^3 ≪_ε Q^(1/2+ε),
sum_{q≤Q} q^(2/3) b(q)^2 ≪_ε Q^(2/3+ε),
sum_{q≤Q} q^(1/3) b(q) ≪_ε Q^(5/6+ε).
```
For clarity, bound Σq^a b(q)^s by Q^(b+ε)Σq^(a−b−ε)b(q)^s; for the four displayed pairs (a,s), the k=1 exponent is at most −1 before subtracting ε, the k=3 exponent is also at most −1, and all other k≥2 give absolutely summable prime powers. The two fixed primes have finite support.

For a term with ℓ error factors and 5−ℓ cubic factors, integrate (1+B)^(−(5−ℓ)/3) over 0≤B≤Q/q, and sum the denominators with φ(q)≤q. The resulting upper bounds (allowing Q^ε) are, in order ℓ=1,…,5,
```
P Q,    Q^(5/2),    P^(−1)Q⁴,    P^(−2)Q^(11/2),    P^(−3)Q⁷.
```
Every term is o(P²) with the chosen Q and sufficiently small ε. In the all-main term one may extend each integral to all β: for q≤√Q the scaled cutoff is at least √Q and the integrable tail costs O(P²Q^(-1/3)); q>√Q costs O(P²Q^(-1/16)) by the weighted series bound. The full integral is P² times the density of Σcⱼ Uⱼ³ at K/P³, for independent uniform Uⱼ on [0,1]. It is uniformly positive on a neighborhood of [1,2] by taking the five contributions in interior subintervals around one fifth of the target. Thus the major arcs contribute ≫P² uniformly.

## Exceptional set and distinctness

Use [Weyl and Hua, in their fixed-polynomial forms](https://assets.cambridge.org/97805216/05830/excerpt/9780521605830_excerpt.pdf). On the minor arcs, Dirichlet approximation to α with denominator bound P³/Q gives a denominator q>Q by the arc definition. Multiplying the approximant by a fixed leading coefficient cⱼ changes the reduced denominator by only a bounded factor and preserves the requisite error bound up to a fixed constant. Hence
```
sup_minor |Fⱼ| ≪_ε P^(1+ε)Q^(−1/4),    ∫₀¹|Fⱼ|⁸ ≪_ε P^(5+ε).
```
Bound one squared factor by its supremum and apply Hölder to the remaining four. By Bessel the sum of squared minor coefficients is O_ε(P^(7+ε)Q^(−1/2)). The number able to cancel an order-P² main term is O_ε(P^(3+ε)Q^(−1/2)). Only O(P⁴) tuples in total repeat an index, so at most O(P²) further targets with order-P² representations can lose all distinct representations. Every selected index is positive and at least two. On dyadic summation, (3−(5/7)/2)/3=37/42, and η may be absorbed into ε. The estimate leaves an unbounded possible exceptional set.

## Separate positive finite checks of the broader geometric sheets

This finite check allows any fifth index ≥1 and uses the broader marked sheet, not the fixed (1,1,3,7) mod 8 subchart. Four indices form an integral sign orbit iff all have one common parity h and their sum is 0 mod 4. FCC requires their sum 4h mod 8. BCC requires that all share a mod-4 residue. The marked FCC sheet additionally requires odd h and two indices each of 1 and 3 mod 4. The exact hit counts were computed by bucketing T(i)+T(j) by the classes of i,j mod 8, combining pairs under those congruence tests, and adding T(t₅).

An independent replay through 100,000 gives misses respectively 5,782 (last 99,677) for marked FCC, 1,070 (last 96,787) for all FCC, 497 (last 66,273) for FCC or BCC, and 257 (last 25,713) for all integral sign orbits. Direct finite pair lookup also verifies that 395,103 has no marked-sheet representation but uses (20,68,74,118;6) on FCC; 96,787 first works in BCC via (37,45,57,61;30); 66,273 needs the other integral sheet via (20,22,52,62;6). The semicolon separates the unrestricted fifth. At 25,713 the orbit constraint fails entirely, but the unrestricted centered indices (5,18,41,43;1) work, allowing a zero term. These are obstruction checks for the ansatz, not counterexamples to Pollock.
