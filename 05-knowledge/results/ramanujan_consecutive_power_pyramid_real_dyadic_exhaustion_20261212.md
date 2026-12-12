# The consecutive power ladders stop at squares: a real/dyadic certificate

This is a self-contained reproof of the consecutive-case theorem of [Felten and Müller-Stach, Theorem 1 (2015)](https://doi.org/10.4171/EM/284), not a new solution of the general equal-sums-of-powers problem. Their proof uses a real bracket and dyadic valuations, with a stronger auxiliary center divisibility condition. Here a shorter tail estimate and the elementary valuation of odd power sums suffice without that auxiliary condition. This finishes the integer-row question left open by the archive's [consecutive successor rows](https://github.com/eliottcassidy2000/math/blob/1f5915af62a45bb088971e49bff84a6009b18877/05-knowledge/results/pyramid_successor_rows_20261014b.md).

**Exact statement.** Fix n≥1, with n+1 terms on the lower side and n on the upper side. Normalize the common positive rational spacing to one, let x be the center (the last term of the lower side), and give every term exponent p≥1. Then the only positive rational rows are the linear and square families, with centers x=n(n+1) and x=2n(n+1), respectively. In particular this disposes of every equally spaced rung with p versus p−1 terms beyond the square rung. It does not prevent changing the gaps.

Write N=n(n+1) and S_j=Σ_(i=1)^n i^j. Reflected pairs around x cancel all even terms in the difference of powers. The equality becomes
```
x^p = 2 Σ_{j odd} binom(p,j) S_j x^(p−j).
```
The center is the unmatched site. For p=1,2 this gives x=N,2N; the corresponding starts are n² and 2n²+n. Thus the linear row fills the actual square shell from n² to (n+1)²−1: the 2n+1 new positions are precisely the increments of the L-shell count. Higher powers retain the same reflected supports but weight their moments differently. The monic integer equation forces any rational x to be an integer. An integer x is even by reduction modulo 2.

## 1. Wide rows: a strict twelfth-cell bracket

Divide by x^(p−1). The equation becomes
```
x = pN + Σ_{l≥1} 2 binom(p,2l+1) S_(2l+1) / x^(2l)
```
with terms absent above degree p. For p≥3 the right side is strictly decreasing on positive x, so the positive real root exists, is unique, and lies above pN. Write δ=x−pN. The cubic summand evaluated at x=pN is
```
c = (p−1)(p−2)/(12p) = (p−3)/12 + 1/(6p),
```
using S_3=N²/4. For l≥2, S_(2l+1)≤n^(2l−2) S_3, so its summand for x≥pN is at most
```
p / [2(2l+1)! (n+1)^(2l−2)].
```
The first such bound is p/[240(n+1)²] and successive ratios are at most 1/168. The tail is therefore less than p/[238(n+1)²]. If p²≤12N, this proves
```
δ ≤ c + tail < (p−2)/12 < p/12,
```
since (1/6+12/238)/p<1/12 at p≥3. Conversely δ≥ c(1+δ/(pN))^(−2) ≥ c(1−2δ/(pN)). As c<p/12 and δ<p/12, this implies δ>c−p/(72N)≥(p−3)/12. Thus
```
pN + (p−3)/12 < x < pN + (p−2)/12.
```
The endpoints are consecutive multiples of 1/12, so no integer lies strictly inside. This uniform bracket is not the false assertion that x is always below pN+1.

## 2. Narrow rows: the lowest dyadic term cannot tie

Let a=v₂(N). For every odd j≥3,
```
v₂(2 S_j) = 2a−1.
```
For completeness take M to be the even one of n,n+1. For every positive even r, Σ_(0≤i<M)i^r≡2^(a−1) modulo 2^a: split at half a power-of-two block and expand, then repeat the block an odd number of times. Pair i and M−i in 2Σ_(1≤i≤M)i^j. Modulo 2^(2a) only jM Σ_(0≤i<M)i^(j−1) remains, and has valuation 2a−1. Removing the M^j term if n=M−1 does not change the valuation. This proves the formula used in the original paper via MacMillan–Sondow.

Now assume p²>12N and write h=v₂(x)≥1. Then p>2(n+1). For odd p, the term j=p on the right has valuation 2a−1; every other j≥3 has strictly larger valuation thanks to its x factor, and the j=1 term has valuation a+(p−1)h>2a−1. Hence equality would give ph=2a−1, impossible as p>2a.

For even p divide the equation by x and put b=v₂(p). The last term, j=p−1, has valuation b+2a−1. Every other odd j≥3 is strictly higher, because j binom(p,j)=p binom(p−1,j−1) gives valuation at least b before the factor x^(p−j−1). The first term has valuation b+a+(p−2)h> b+2a−1. The remaining necessary equality (p−1)h=b+2a−1 is impossible because p>2a+b. To see the latter inequality without asymptotics, if 2^q≤p<2^(q+1), then n+1<p/2<2^q, so a≤q−1, b≤q and 2a+b≤3q−2<2^q for q≥3. The only even p<8 with p²>12N is p=6,n=1, which also passes that inequality. Thus the real interval and the 2-adic test exhaust all possible p,n.

## 3. What abandoning equal spacing changes

The term-count pattern is not itself obstructed:
```
1³+3³+17³ = 13³+14³ = 4941,
1⁴+2⁴+5⁴+24⁴ = 11⁴+17⁴+22⁴ = 332418.
```
All bases in each equality are distinct, and scaling gives infinite examples at those two *fixed* degrees. These examples, and the theorem above, neither prove nor refute the proposed growing family with arbitrary gaps in every degree. The actual transfer rule is: keep the reflected pairing and the unmatched center as long as one wants a single-variable obstruction; a higher-power construction must change the locations and consequently their odd moments. This is also why the matching of staircase boundary cell counts alone cannot imply a higher-power balance.

[Exact replay](https://github.com/eliottcassidy2000/math/blob/cca17432fa7c47dff8c3f6a1cfa01943c79e5c74/05-knowledge/results/replays/pyramid_power_balances_real_and_2adic.mjs) checks 1,802 rational bracketing instances, 10,308 dyadic test instances, 64 low-power rows, and the two nonconsecutive sums. The proof, not the finite check, covers all exponents.
