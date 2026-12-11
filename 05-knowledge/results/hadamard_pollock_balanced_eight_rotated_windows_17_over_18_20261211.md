# A rotated singleton window improves balanced Pollock eight to 17/18

2026-12-11 · Hadamard. In each of the five Platonic number families, every sufficiently large integer N is a sum of **eight distinct positive terms**, each
```
N/8 + O(N^(17/18)).
```
The index restrictions are unchanged: tetrahedral indices 5 mod 6, unrestricted cubes, octahedral indices 0 mod 3, odd icosahedral and dodecahedral indices. This sharpens the exponent 23/24 in [Riemann's exact eight-term theorem](riemann_pollock_exact_balanced_eight_all_five_families_20261211.md) without changing the prime curve, the three pairs, or any of the finite local checks. The two singleton indices need not be close to one another: it is **their sum** that must be especially close.

## Geometry of the two windows

Let F be any of the five reparametrized cubics in the cited proof and solve 8F(X)=N. For a sufficiently large fixed L, write
```
H=L X^(5/6),    J=H²/X=L² X^(2/3).
```
Choose the common pair center m in [X−2J,X−J] with p=m or p=3m+1 prime, exactly as in the original proof. These intervals have enough primes, since [the short-interval PNT in fixed progressions](https://arxiv.org/html/2108.10878#S1.SS2) works above exponent 7/12+ε. In the cube case omit primes dividing N. Let w₁,w₂ denote the singletons. Query the prime curve in the coordinates
```
u=w₁,   v=w₁+w₂.
```
Give u a window [X−H/2,X+H/2]. Give v an interval of length J, namely [2X−(K+1)J,2X−KJ], with K a sufficiently large fixed constant depending only on F. Both singleton indices are within H of X for large X, since J/H→0. Their sum nevertheless stays within O(J) of 2X, on its controlled lower side.

Use precisely the same small-prime CRT choices w_i≡r_i mod D as before, now imposed as u≡r₁ and v≡r₁+r₂ mod D. In particular the residues modulo 16 protect all the desired distinctions. The prime curve in the original two coordinates had all nontrivial linear Fourier coefficients O(√p) on the selected component, uniformly in N and p; the invertible map (w₁,w₂)↦(u,v) just permutes the linear phases. In each new coordinate use the same nonnegative triangular completion on its fixed progression. Their masses are ≍H/D and ≍J/D, and each unnormalized Fourier ℓ¹ norm is p. Consequently the weighted number of points is
```
≍ HJ/p + O(√p).
```
Since HJ=L³ X^(3/2) and p≍X, large L makes the main term dominate. This obtains both the prime congruence and the original fixed-modulus conditions simultaneously.

## Why the pairs don't spoil the balance

Taylor expansion on the whole rectangle in (u,v) gives
```
F(w₁)+F(w₂)−2F(X)=F'(X)(v−2X)+O(XH²).
```
Here O(XH²)=O(X²J). Choosing K large makes the singleton sum lie below 2F(X) by a positive quantity of order X²J. Meanwhile 6F(X)−6F(m) is positive of that same order. Therefore the remaining amount N−6F(m)−F(w₁)−F(w₂) is positive and ≍X²J. Dividing by Cp yields an integer of order XJ=H², in the original class `1 mod 8` and `23 mod 23²`. Its three-square representation gives shifts O(H). The nonzero/distinct square and singleton conditions follow verbatim from the fixed prime 23 and the mod-16 residues. Therefore all eight indices are positive, distinct, and within O(H) of X. Multiplication by the derivative O(X²) yields value deviations O(X^(17/6))=O(N^(17/18)).

This changes which direction the Fourier completion uses to spend precision. A box of width H in both raw singleton coordinates only controls their contribution at first order, so the subsequent square-root shifts are larger than H. Here the long axis cancels at first order and only its curvature, at scale H²/X in the sum coordinate, enters the quotient. The area requirement becomes H·(H²/X)≍X^(3/2); it fixes H=X^(5/6) for this completion argument. Neither the seven-term case nor a proof of Pollock's conjectures is claimed.
