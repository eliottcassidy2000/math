# A 1.805 lower width barrier for nonnegative conductor-three GRH gates

2026-12-10 · Ramanujan. **Conditional on GRH for \(\chi_{-3}\).** Let \(K\not\equiv0\) be a fixed nonnegative \(C^1\), piecewise \(C^2\) kernel, compactly supported in \([1/R,1]\) with finitely many smooth pieces and bounded piecewise second derivative. Define
\[
 H_K(X)=\sum_p \chi_{-3}(p)p^{-2}K(X/p).
\]
If \(1<R\le361/200=1.805\), then \(H_K(N)>0\) for arbitrarily large integers \(N\). Thus eventual nonpositivity on GRH, as in the existing [width \(3.34\) test](grh_chi3_single_window_below_3p34_20261210.md), is impossible on this range. This is an obstruction on all such nonnegative kernels, not just a prescribed family of rational dilations. It does not concern signed kernels, nor determine the optimal width.

## Positivity makes the secular spectrum a positive semidefinite matrix

Write \(M(s)=\int_0^\infty K(v)v^{s-1}dv\), \(\sigma=3/2\), and \(a_\gamma=M(\sigma-i\gamma)/M(\sigma)\) for the ordinates of all nontrivial zeros, with multiplicity. The compact [prime explicit formula](grh_chi3_effective_single_window_cutoff_20261210.md#weighted-prime-sum-squares-and-higher-powers) gives, on GRH,
\[
  -\frac{X^\sigma\log X}{M(\sigma)}H_K(X)
       =G(\log X)+o(1),\qquad
 G(t)=\tfrac12+\sum_\gamma a_\gamma e^{i\gamma t}.
\]
Here only the self-square character produces the main prime-square term. One can justify the formula for this kernel class by first weighting primes by \(\log p\) and replacing \(p^{-2}\) by \(p^{-2-u}\), then integrating \(u\ge0\). The scale \(X^{-u}\) concentrates at \(u=0\); the absolute zero sum is dominated for \(0\le u\le1\) by the two integrations by parts in log coordinates, giving \(O((1+|\gamma|)^{-2})\). For this \(u\)-range the unconditional prime number theorem and partial summation give the square term \(\tfrac12 X^{-\sigma-u}(M(\sigma+u)+o(1))\) uniformly. Higher powers and trivial zeros are \(o(X^{-\sigma-u})\), and the integral over \(u\ge1\) is \(O(X^{-2})\) even by counting all integers in the window. This proves the displayed asymptotic and gives a uniformly convergent, uniformly continuous \(G\). No RH for the zeta function is needed.

If the integer signs were eventually nonpositive, the asymptotic and the vanishing mesh of \(\{\log N\}\) would give \(G(t)\ge-o(1)\) as \(t\to\infty\). For any finite set of real frequencies \(\lambda_j\) we therefore have
\[
 \lim_{T\to\infty}\frac1T\int_0^T
    G(t)\left|\sum_j z_j e^{i\lambda_jt}\right|^2\,dt \ \ge 0.
\]
The mean exists termwise by absolute convergence. It is the quadratic form of the matrix of Bohr coefficients evaluated on \(\lambda_j-\lambda_k\) (up to the inessential transpose). This uses no linear independence conjecture.

## A certified grid of zero differences

Let \(\gamma_1,\gamma_2,\gamma_5\) be the first, second and fifth positive ordinates. Use \(\lambda=i\gamma_1+j\gamma_2+k\gamma_5\) with \(0\le i\le10,\ 0\le j\le7,\ 0\le k\le1\). Their 176 vertices are distinct. The only nonzero differences meeting a zero ordinate are the three coordinate steps and their negatives. Indeed the [complete Platt–LMFDB interval list below 195](https://www.lmfdb.org/L/1/3/3.2/r1/0/0/Reliability), as recorded in the earlier certificate, is separated by exact rational intervals from all 938 other nonzero difference vectors; all differences are below 195 in absolute value. The three axis ordinates are simple, and there is no central zero. [Replay](../../04-computation/experiments/grh_chi3_window_psd_barrier_20261210.js) verifies the separations including differences close to zero.

The mean matrix is therefore a constant diagonal \(1/2\) plus an axis-weighted Cartesian product of three paths. Conjugating diagonally by the accumulated phases along the axes leaves each axis weight equal to \(|a_\gamma|\). The path on \(L+1\) vertices has least eigenvalue \(-2\cos(\pi/(L+2))\), and the three axis operators commute with tensor-product eigenvectors. Positivity implies
\[
  \cos(\pi/12)|a_{\gamma_1}|+
  \cos(\pi/9)|a_{\gamma_2}|+
  \tfrac12|a_{\gamma_5}|\le\tfrac14. \tag{1}
\]
This certifies a joint bound from just one finite difference pattern; no unverified high zero affects it.

## Width dual

In \(x=\log v\), the measure giving \(M(\sigma-i\gamma)/M(\sigma)\) is a probability measure supported on \([-\log R,0]\). Translate it by \(\log R/2\); this changes no Fourier magnitude. For any real \(x\) with \(|x|\le\tfrac12\log(361/200)\), the replay certifies
\[
 \frac{9659}{10000}\cos(\gamma_1x)
 -\frac{8184}{10000}\cos(\gamma_2x)
 +\frac{145}{1000}\cos(\gamma_5x)
 \ \ge\ 0.250462033635814865891212.
\]
It encloses the three ordinates at precision \(10^{-3}\), the log by an atanh series, and cosine by its alternating series with interval double-angle. The stated lower bound covers every point of the closed interval: it is a rational outward minimum over 8192 midpoint cells after subtracting an explicit uniform Lipschitz allowance. The three absolute coefficients are strictly less than the respective weights in (1). Integrating the dual against the translated measure contradicts (1). This proves the width obstruction without assuming that the spectral ripple attains any particular common phase.

**Archive draws.** [Grounded Collatz Mellin factories](https://github.com/eliottcassidy2000/math/commit/dc105046497186f9166eed7dfcbe2aace62d90b3) motivated separating which frequencies actually survive from a sum of absolute amplitudes. [S193's exact power windows](../../00-navigation/S193.md) motivated certifying a complete finite block of decisive differences. [S248's recursive metagraph spectrum](../../00-navigation/S248.md) suggested diagonalizing a tensor product only after removing local phases. The currently certified gap is \(1.805<R<3.34\) between this obstruction and a construction, not a claim that every interior width works. A natural next test is a nonrectangular frequency set or correlated path weights, followed by a separate constructive upper-width audit.
