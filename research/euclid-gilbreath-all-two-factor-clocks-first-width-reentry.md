# All two-factor Gilbreath trace clocks first re-enter at 2P−1

This upgrades [Lagrange's finite width scans](https://github.com/eliottcassidy2000/math/blob/26a206a25348efdd1ddb3fbdc3ad2a518e82a831/research/lagrange-gilbreath-trace-clock-tap-law-and-width-reentry.md) to a theorem for every two-factor clock from the [CRT construction](https://github.com/eliottcassidy2000/math/blob/d4977fade5f4df8070567ec5618bfab79d39c8d1/research/cauchy-gilbreath-odd-sparse-crt-trace-cycles.md), regardless of the primitive choices. The statement uses only the two periodic two-level autocorrelations. It is about formal parity histories, not prime occurrence.

Let 3≤p≤q be the two coprime trace periods and P=pq. In signs the clock is a_i=x_i y_i, where each factor has total −1 and periodic autocorrelation equal to its period at zero and −1 elsewhere. Its total is +1. A width H passes the strict-half budget precisely when every length-H signed window has positive sum. No H<P passes, by averaging; P passes. I prove all P<H<2P−1 fail and 2P−1 passes (as does 2P).

Put S_L(i)=Σ_(t=0)^(L−1) a_(i+t). Width P+r passes iff every S_r(i)≥0, equivalently every S_(P−r)(i)≤1. If L=P−r and every S_L≤1, then −L≤S_L≤1 and
```
M(L):=Σ_i S_L(i)^2 ≤ L(P−L+1).
```
Indeed (S_L+L)(S_L−1)≤0 pointwise and Σ_i S_L=L. **The actual M(L) strictly exceeds that bound for every 2≤L≤P−2.**

For n=p,q let D_n(L) be the sum of squares of the residue occupancies of 0,…,L−1 modulo n. The periodic autocorrelation of a at displacement t is
```
((p+1)·1_(p|t)−1)((q+1)·1_(q|t)−1).
```
This is the product of autocorrelations by the Chinese remainder theorem. Since L≤P, summing over ordered pairs of taps gives
```
M(L) = L²−(p+1)D_p(L)−(q+1)D_q(L)+(p+1)(q+1)L.
```
The excess E(L)=M(L)−L(P−L+1) is invariant under L↔P−L, since the complementary window has sum 1−S_L. Thus assume 2≤L≤P/2. Write t_n=L mod n; then D_n=L²/n+t_n(1−t_n/n).

* If L≤q, D_q=L, and D_p≤L²/p+L(1−1/p). Substitution in E=2L²+(p+q)L−(p+1)D_p−(q+1)D_q gives E≥(1−1/p)L(L−1)>0.
* If L≥q, then E=L(p+q)(1−L/P)−(p+1)t_p(1−t_p/p)−(q+1)t_q(1−t_q/q). The positive term is at least q(p+q)/2. The other terms total at most [p(p+1)+q(q+1)]/4. The difference is strictly positive: 4 times that lower bound is q²+2pq−p²−p−q>0 for q≥p≥3.

This rules out r=2,…,P−2. For r=1, a negative sign exists, so failure is immediate. For r=P−1 the complementary window has one sign and is automatically ≤1, which proves first re-entry at 2P−1. For any larger width kP+r the exact criterion is k+min_i S_r(i)>0, so this first re-entry does **not** assert permanent feasibility as the width grows.

The proof shows why small-tap counts alone need not suffice: it uses the full second moment across a moving window, but it computes that moment from only the two exact autocorrelations. Six- or higher-factor versions have different inclusion-exclusion terms and are not asserted.
