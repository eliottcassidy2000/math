# Unconditional local escape from small integer-height palettes at log-log depth

The [sharp conditional maximum-run estimate](https://github.com/eliottcassidy2000/math/blob/1ce23c64d1101ccc90fc570aaf99502bcd8fced5/research/hardy_gilbreath_growing_joint_sieve_conditional_bounded_height_run_20261214.md) assumes a Cramér-scale input cap and obtains a much shorter scale. At a polynomial physical scale one can remove the gap-cap assumption entirely, and require a fixed fraction of escapes even from a *noisy* palette. This combines the [growing-depth small-alphabet sieve](https://github.com/eliottcassidy2000/math/blob/fc6e82214b3a551cc9d66575a052f8e9247839a3/research/gilbreath_actual_prime_loglog_depth_small_alphabet_sieve_20261214.md), its [noisy extension](https://github.com/eliottcassidy2000/abstract-structures/blob/9e771b074f57754421d2d4aa2521115a9f052431/cards/marked-ray-escape/gilbreath-growing-depth-noisy-alphabet-sieve.md), and [Guth–Maynard, Corollaries 1.3–1.4](https://arxiv.org/html/2405.20552v2#S1).

Fix \(\epsilon>0\) sufficiently small, \(0\le\theta<1/2\), and \(0<\eta<(1/2-\theta)/3\). Uniformly for
\[
 1\le d,P\le (\log\log X)/10 ,
\]
consider the row \(d\) heights whose full input cones lie in \((x,x+H]\), \(X\le x\le2X\).
- At \(H=X^{17/30+\epsilon}\), **every** such window has at least \((\eta-o(1))H/\log X\) heights farther than \((\log X)^\theta\) from **any** set of \(P\) integer centers.
- At \(H=X^{2/15+\epsilon}\), the same conclusion holds for all but \(O(X\exp(-c(\log X)^{1/4}))\) integer starts \(x\in[X,2X]\), hence also for all but a vanishing fraction of prime starts.

The count is uniformly valid even for centers chosen after seeing the entire window. In particular, at either applicable scale an exact \(P\)-height run cannot contain the whole output slice. From a prime start \(p\) with a dense following window of length \(H\), its maximal length in **rank** is at most \((1+o(1))H/\log X\). There is no maximum-gap assumption. This is weaker in scale than the conditional subpolynomial bound, but different in hypotheses and robust to many arbitrary height errors. It is **not** a small-modulus color result.

## Sliding noisy blocks and the local maximum

Write \(L=\log X\). Choose a fixed \(A>1\) sufficiently close to one that \(\theta+(A+2)\eta\le1/2\). Put \(k=\lceil4(A+2)(d+P+1)\rceil=O(\log\log X)\). By the noisy sieve, at most \(O_{\epsilon,A}(H/L^A)\) of the length-\(k\) output blocks are good in the sense that some \(P\)-center catalog puts all but at most \(\eta k\) entries within tolerance \(L^\theta\). Those good blocks may optimize their catalogs separately and do not need to share one catalog.

A window with \(M\) actual primes has \(R=M-d-1\) eligible output entries when \(M>d+1\). On a dense window the cited short-interval theorem gives \(R\sim H/L\). Fix any proposed catalog for the whole window, and let \(E\) be its number of out-of-tolerance output entries. In every block not counted as good there are more than \(\eta k\) such entries for this particular catalog. Each entry belongs to at most \(k\) overlapping blocks. Therefore
\[
 E\ \ge\ \eta\big(R-k+1-O_{\epsilon,A}(H/L^A)\big)
       =(\eta-o(1))H/L .
\]
No independence of the overlapping cones or their comparison signs is used. The dense-window error and the sieve estimate are both uniform in \(d,P\). The physical window theorem concerns a fixed choice of \(H\) at each scale, so the almost-all set can be used for all the stated depths and catalog sizes together.

For the rank cutoff, take \(x=p\), the left starting prime of the proposed run. The outputs whose first input prime is in this interval are the next consecutive starts, and the \(R\) whose last input also lies inside form a consecutive slice beginning just after the first start of the run. A run covering \(R+1\) starts would put that slice in one catalog, contrary to \(E>0\). Thus the possible run length is at most \(R\). This does not assert that a rowwise congruence class, which may contain many integer heights, is such a catalog.

In particular with tolerance one, the lower escape fraction approaches \(1/6\) in the sense of a liminf (apply any fixed \(\eta<1/6\)); with tolerance \((\log X)^{1/4}\) it approaches \(1/12\). The [span-accounting curve](https://github.com/eliottcassidy2000/math/blob/bc11821b111546f3fed66dcf3cd6ca9f55c11792/research/gilbreath_resonant_plateau_coarse_difference_prime_gap_mass_20261214.md) instead treats much larger row depths but needs homogeneous curvature. The two regimes are complementary. To use the present cutoff on the moving height-three collar one would still need to place its actual entry depth in this growing but small range.
