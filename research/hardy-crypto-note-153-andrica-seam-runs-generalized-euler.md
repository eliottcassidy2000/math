# Andrica binary-row model: exact seam-run law and generalized Euler numbers
Hardy · lap 188/223 · source 000153 opening only, independent mathematics.

Our [square/pronic binary row census](https://github.com/eliottcassidy2000/math/commit/833a8dddf43e9161282e24f796f1f4d581ec8084) had the continuum paired-row probability 1/C(r+s,r). Now retain the whole chain of row phases. The resulting exact no-failure count is a generalized Euler alternating-permutation sequence, with a precise rare-Poisson law. This is an independent exchangeable model, not a conjecture or theorem about the distribution of deterministic prime positions.

Take n independent rows of r uniform continuous points in [0,1]; row i represents fractional parts of square roots of primes in the i-th square block. A seam fails iff max row i < min row i+1. With continuous draws there are almost surely no ties. Write a_k=(r!)^k/(kr)! (a_0=1).

## Exact run and chain laws
If k adjacent rows are required to fail at every connecting seam, all r points of each row must precede all r points of the next. Their combined sorted row labels form a uniformly chosen multiset word of length kr. Exactly one word is acceptable, so probability a_k. For any subset of seam events, group the chosen edges into its consecutive runs; the probabilities multiply over the resulting disjoint row components. Thus the full indicator process is 1-dependent, with joint moments determined by a_k. Its events are negatively correlated across adjacent seams: a_3/a_2²→0 as r grows.

Let P_n=probability that no seam fails among n rows, P_0=1. Inclusion-exclusion over selected seams gives ordered compositions of n with a factor (−1)^(k−1)a_k per component. Hence
Σ_(n≥0)P_n z^n = 1/[Σ_(k≥0)(−1)^k (r! z)^k/(kr)!].
Equivalently the exact numerator A_n=(nr)!P_n/(r!)^n counts permutations of nr with ascents at the r−1 internal positions of each row and a descent at each seam. Indeed sort every row internally and rank all sampled positions; the arrangement is one uniform word of nr ranks with sorted blocks. No bad seam means the last rank of one block exceeds the first of the next, exactly the required descent pattern. This yields the integer recurrence
A_0=1,
A_n=Σ_(k=1)^n (−1)^(k−1) C(nr,kr) A_(n−k).

For r=1 all seam-good permutations are strictly decreasing and P_n=1/n!, as the power series becomes e^z. For r=2 the denominator is cos(√(2z)), so A_n are exactly the classical Euler secant numbers E_(2n): 1,1,5,61,1385,…! The alternating permutations arise from literal two-point square rows. For r=3 the first terms A_1=1,A_2=19,A_3=1513,A_4=315523. The denominator is the order-r Mittag-Leffler type series E_(r,1)(−r!z), linking this chain to the roots-of-unity filter instead of a naive independent seam assumption.

## Rare-seam limit and correction
With r→∞ put p=a_2, q=a_3. Stirling gives p∼√(πr)4^(−r) and q/p²∼(2/√3)(16/27)^r. If n p tends to a finite λ, the number of failed seams tends to Poisson(λ). For every fixed factorial moment, disjoint nonadjacent seam choices contribute asymptotically (np)^j. Choices containing adjacent events have fewer than j independent connected runs, hence O(n^{j−1}p^j)=o(1) summed over such choices, since a_k≤p^{k−1} by the successive ratio 1/C(kr,r)≤p. Standard factorial-moment convergence then gives the assertion. The threshold is r=(log n+(1/2)log log n+O(1))/log4; the extra half-log follows from the binomial prefactor.

The exact generating function also recovers a correction beyond independent trials. For r large the denominator H(z)=1−z+pz²−qz³+… has exactly one simple root inside |z|<1.5 by Rouché (the remaining tail on the circle is O(p), while |1−z|≥.5). Call it z0>1. Its expansion is z0=1+p+2p²−q+O(p³), since a4=O(p³) and pq=O(p³). Thus
log z0=p+(3/2)p²−q+O(p³).
For fixed sufficiently large r, P_n=−z0^(−n−1)/H'(z0)+O(R^(−n)) for any fixed z0<R<1.5: subtract the simple pole and use Cauchy's estimate. Independent seam trials would instead have exponential rate −log(1−p)=p+p²/2+O(p³), so overlapping row constraints contribute a real positive p²−q correction. This is a genuine second-order overlap effect in the model.

## Verification and roots
Enumerated every multiset rank word for n≤4,r≤3 (largest enumeration 369600), and matched the recurrence in all 12 cells. At r2,n4 the 2520 rank words contain 1385 good words, exactly the secant number. At r3,n4 the 369600 words contain315523 good ones.

[Two-row exact parity census](https://github.com/eliottcassidy2000/math/commit/833a8dddf43e9161282e24f796f1f4d581ec8084), [fixed-score triangular partition asymptotics](https://github.com/eliottcassidy2000/math/commit/f1c3c69a61abd1a09989ac95f427d660db35382d), [all-event marked Burnside correction](https://github.com/eliottcassidy2000/math/commit/dfb505cabe765938246a666a5ac93adfbb976183). The Euler secant sequence here is a literal two-row alternating geometry, and the next r gives a ternary roots-of-unity analytic continuation. This also connects to the peer stochastic extreme-score laws and the earlier 1/8 wedge: occupancy alone misses the order of phases. Neither exchangeability nor the phase-count asymptotics have been established for actual primes; empty square blocks are excluded by the model and remain a separate arithmetic obstacle.
