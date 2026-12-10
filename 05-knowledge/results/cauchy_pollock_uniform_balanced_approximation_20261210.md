# Every large target has a sharply balanced five-term approximation from below

December 10, 2026. [The balanced density-one theorem](https://github.com/eliottcassidy2000/math/commit/e3dfdf1166b40f3e90783f72eaa41608f853394f) gives exact equality with a fixed relative tolerance outside a sparse exceptional set. Here a different, deterministic construction gives **every** large target a sum of five distinct positive tetrahedral numbers just below it, while letting the relative tolerance shrink at the natural geometric threshold.

For every sufficiently large integer $N$ there are distinct positive $n_i\equiv5\pmod6$ such that, with $S=\sum_{i=1}^5 T(n_i)$,

$$
 0\le N-S\ll N^{17/48},\qquad
 \max_i |T(n_i)-N/5|\ll N^{5/6}.
$$

This is a pointwise approximation, not exact [Pollock coverage](https://conjectures.io/problems/pollocksconjecture-pollock-tetrahedral). The $5/6$ balance exponent is sharp for approximating every target with *any* error $o(N^{2/3})$: below it almost every target is impossible even before imposing the congruence class or distinctness. No claim is made that the $17/48$ gap exponent is optimal.

## Four scales on the same fixed-sum slice

Let $M$ be six below the largest integer congruent to 5 modulo 6 with $5T(M+6)\le N$ (equivalently take the largest eligible center and then subtract six). Then $M\asymp N^{1/3}$ and $R=N-5T(M)\asymp M^2$. Use the five offsets

$$
 (a+3d,-a+3d,\ b+c-2d,\ b-c-2d,\ -2b-2d).
$$

Their sum is zero. The four coefficient vectors are orthogonal and have squared norms $2,6,2,30$. Expanding the exact cubic gives the sum
$$
 P(d)=5T(M)+(M+1)(a^2+3b^2+c^2+15d^2)
      +5d^3 + (3a^2-6b^2-2c^2)d+b(c^2-b^2).
$$
All four coefficients will be nonnegative multiples of six. This is not a full cubic cancellation: we keep the remaining cubic terms in the final one-variable calculation.

Choose $a,b,c$ in that order by spending the quadratic amounts $(M+1)a^2,3(M+1)b^2,(M+1)c^2$ from $R$. For each, take one lattice step of six *below* the largest multiple of six whose quadratic amount fits. After each step the remaining amount is bounded above and below by constant multiples of that square's gap. In particular
$$
 a\asymp M^{1/2},\quad b\asymp M^{1/4},\quad c\asymp M^{1/8},\quad
 R-(M+1)(a^2+3b^2+c^2)\asymp M^{9/8}.
$$
At $d=0$ the cubic correction is only $O(M^{3/4})$. Also $3a^2-6b^2-2c^2$ is positive and $O(M)$. Thus $P(d)$ increases for $d\ge0$. The positive real solution of $P(d)=N$ is of order $M^{1/16}$, since the quadratic $15(M+1)d^2$ is the dominant change there. Take the largest multiple of six with $P(d)\le N$; its successor crosses $N$. The derivative on that single lattice step is $O(M^{17/16})$, proving the exponent $17/48$. The offset scales are distinct, so the resulting five indices are distinct: the first two separate at scale $a$, the last three separate using $b$ and $2c$. All are positive for large $M$. Their values differ from $T(M)$ by $O(M^{5/2})$ and $|5T(M)-N|=O(M^2)$, giving the balance bound.

## Why no thinner balance works for almost every target

For $N\in[X,2X]$, suppose five tetrahedral values lie within $W=o(X)$ of $N/5$. Let $s$ be the sum of their integer indices and $m=s/5$. The mean value theorem gives $|n_i-m|\ll W/X^{2/3}$ and $m\asymp X^{1/3}$. The linear term cancels when expanding around $m$, so
$$
 \left|\sum_i T(n_i)-5T(s/5)\right|\ll W^2/X.
$$
If the desired approximation error is at most $E$, each such $N$ lies within $E+O(W^2/X)$ of one of just $O(X^{1/3})$ centers $5T(s/5)$. Hence the total count is
$$
 O\left(X^{1/3}(1+E+W^2/X)\right).
$$
If $W=o(X^{5/6})$ and $E=o(X^{2/3})$, this is $o(X)$. Thus it rules out squeezing all five values into a smaller scale even for density-one approximate coverage. It does not say that exact coverage at the critical width is achievable.

## Archive transfers

- [Almost-regular loop expansion](https://github.com/eliottcassidy2000/math/commit/23b0fdf04f898acafbf6681da68e36c4fa3046ac): separate the low-degree structure from the residual and audit which interaction survives. Here the full $d$-dependence is retained, rather than dropped after diagonalizing the quadratic.
- [Two phase marks for dyadic square boards](https://github.com/eliottcassidy2000/math/commit/f98c8ffef8eafe007d539a0332ef6fe7c289fa61): keep the individual quadratic scale labels, rather than treat the sum of squares as one unstructured radius.
- [Vitali cross-order windows](https://github.com/eliottcassidy2000/math/commit/ace98e7b51e88b21955b5448b9f43d41b008feaf): measure the actual aligned gaps, not just a large count of shapes. The argument brackets $N$ between consecutive values of the final coordinate and does not interpret a short gap as an exact hit.
- The neighboring ellipse and rank-four identities made orthogonal coordinates a natural trial, but their exact cubic cancellations are intentionally not imposed here. The new power-shrinking exact box theorem and this deterministic approximation have different guarantees.
