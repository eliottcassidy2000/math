# The cost of one spare label has a factorial asymptotic

2026-12-16. For fixed depth d, the [all-depth exact catalogue recurrence](https://github.com/eliottcassidy2000/math/blob/131c5294a175644c33c5a81b112937325e50cd23/research/gilbreath-exact-deletion-proof-diameter-at-every-depth.md) (also [found independently](https://github.com/eliottcassidy2000/math/blob/0bbb723dca1dedc6d5a6bb1d7213fc6eafaba611/research/gilbreath-deletion-proof-catalogues-exact-diameter-all-depths.md)) gives exponential growth in catalogue size. There is a different asymptotic when **depth** varies and the catalogue has exactly one spare label. Its minimum diameter is
```
                     a_(d+1) ~ C · d! · d^(−1/e)
```
for an explicit positive constant C below. With zero spare labels the same all-up word requires only 2^d−1. The factorial cost here is for surviving arbitrary deletion, not for alternating the comparison direction on one fixed list.

## From the exact recurrence to one singularity

For the universal prefix write a_0=0,a_1=1,a_2=3, g_(n+1)=a_(n+1)−a_n and N_n=Δ^n a_0. The anchored recurrence gives g_(n+1)=n g_n−N_n+1 for n≥2. This identity also holds at n=0 with the natural convention; at n=1 the left side is one larger. With G(z)=Σ a_n z^n/n!, the gap transform is G'−G and the Newton transform is e^(−z)G. Hence
```
(1−z)(G'−G)=e^z+z−e^(−z)G.
```
The coefficients initially define an analytic function at zero, for example from positive Newton coefficients and g_(n+1)≤n g_n+1.

Set α=e^(−1), R=e^z(e^z+z), F=G−R, and b(z)=(e^(−z)−α)/(1−z), an entire function after removing its value at one. The homogeneous solution for F, normalized at zero, is
```
H(z)=exp(z−integral_0^z b(t)dt) * (1−z)^α.
```
Indeed F'=(1−e^(−z)/(1−z))F−(e^(2z)+e^z) and F(0)=−1. Variation of constants gives
```
F(z)/H(z)=−1−integral_0^z (e^(2t)+e^t)/H(t) dt.
```
The integral to 1 converges since α<1. Let J=1+integral_0^1 (e^(2t)+e^t)/H(t)dt, which is strictly positive, and h=exp(1−integral_0^1 b(t)dt)>0. The local solution is an analytic part minus J H(z): the remaining integral from z to 1 is (1−z)^(1−α) times a function analytic near one, and multiplying by H gives an analytic function there. The differential equation has no other finite singularities, and the solution continues through a slit domain around the convergence circle.

[Flajolet–Odlyzko transfer](https://epubs.siam.org/doi/10.1137/0403019) now yields a_n/n! ∼ C n^(−1−α) with C=−Jh/Γ(−α)>0. Taking n=d+1 gives the stated one-spare result. In particular the singular coefficient is nonzero by a real positive integral, not an unproved assumption about the dominant branch.

No statement about the actual diameter of a sieve-selected prime block or the left wall at 2 is used.
