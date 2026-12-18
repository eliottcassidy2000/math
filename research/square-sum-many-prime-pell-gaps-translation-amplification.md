# Near-optimal longest gaps for many-prime Pell clocks

This strengthens the [fourth-moment gap law](https://github.com/eliottcassidy2000/math/commit/f6b67fce6ef7598758bc1aa546c07e5780efc238) by using the subset-sum structure twice: first for low uncovered measure, then to add independent translations of the *same* bank. In the fixed-r Haar prime-phase limit specified there, let Delta be the maximum gap divided by the unit period, for r distinct admissible prime factors outside 13. For k=ceil(sqrt(r)) and sufficiently large r,

    Pr{Delta > 4·2^(-r+4k)} ≤ 2^(1-k)+2^(-r).

Since the whole clock has at most 2^(r+1) phases, deterministically Delta ≥ 2^(-r-1). In particular -(log_2 Delta)/r tends to 1 in probability (first take the classical prime-phase limit at each fixed r, then let r grow). This is the optimal exponential rate; the subexponential loss in the bound is not claimed sharp.

## Pairwise independence gives area, not full coverage

Drop one fixed baseline translate from the primitive phase bank. The remaining signed sums, up to a common translation, are all subset sums of r independent uniform circle increments u_i=2 theta_i. The common translation need not be independent; it does not affect the largest gap. Use the first r-k increments to form a bank S_0. All M=2^(r-k)-1 nonempty subset sums are individually uniform and pairwise independent: the two corresponding distinct nonzero 0/1 rows are linearly independent over R and their integer torus map is onto.

Set N=floor(2^(r-4k)) and delta=1/N. Let U be the set of circle points not covered by S_0+[0,delta]. For each fixed point x, the count of nonempty subset sums in [x-delta,x] has mean M delta and variance at most M delta. The second-moment inequality gives Pr{x in U}≤1/(M delta), hence E mu(U) ≤ N/M ≤ 2^(1-3k). By Markov, mu(U)≤2^(-2k) except with probability ≤2^(1-k).

## Spend the remaining factors on new perspectives

For each of the last k increments u_j the full bank includes S_0+u_j, using exactly that later factor. Conditional on the first bank, the uncovered sets U+u_j are independent random translations. On the good event, any one fixed grid point escapes all k such covers with probability ≤mu(U)^k≤2^(-2k²). A union bound over the N regular grid points costs at most N·2^(-2k²)≤2^(-r). Thus each grid point lies no more than delta after an actual full-bank phase. No cyclic gap can exceed 2delta. Since N≥2^(r-4k)/2, this proves the advertised bound.

The mechanism is exactly a reusable translate, not an assertion that all 2^r rays are independent. The first stage retains the shapes of all gaps but only charges their total measure; the second stage hides those same gaps behind genuinely independent new shore choices. It is the set-coverage analog of [the divisor reflection's safe-point transport](https://arxiv.org/html/2612.28414v1#S4.SS1) and the archive's [graded Walsh sign bank](https://github.com/eliottcassidy2000/math/commit/14fead864f5f77c75d706c27c3a73577cea22dca). The arithmetic input remains fixed-sector Hecke equidistribution from the [first-hit law](https://github.com/eliottcassidy2000/math/commit/68b88ebc504e7328ab3f78e8b1446e05c49c2983), not GRH or equidistribution at scales shrinking with the prime cutoff.
