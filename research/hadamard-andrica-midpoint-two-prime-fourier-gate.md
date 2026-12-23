# The Andrica Toeplitz gate is a two-prime correlation theorem

Companion to [the low-frequency Selberg energy gate](https://github.com/eliottcassidy2000/math/commit/510cc255fded87bba01ea3650aa0692e2fe0196f). This version removes the nonlinear positive-part operator entirely. It does not assume a fourth moment and does not introduce a false periodic seam.

Let h=floor(sqrt X). Choose once a nonnegative C² function rho, supported in [1/2,7/2], equal to 1 on [1,5/2], bounded above by 1. Put
```
W_j(t)=rho(t/X) exp(-2pi i j(t-X/2)/(3X)),
D(t)=theta(t+h)-theta(t)-h,
M_j=integral W_j(t) D(t)^2 dt.
```
Here the positive measure rho(t/X)D(t)^2 dt sits on a circle of length 3X, and the exact Andrica interval still forces a segment of mass h³. The Fejer certificate from the companion holds unchanged with this longer circle. In particular with K<=sqrt(X)/2 if M0+2 sum_{j<K}(1-j/K)|M_j|<0.94 K h³ there is no failure beginning in [X,2X].

**Exact pair formula.** Write I_p=[p-h,p), w_p=log p. Expanding the square gives
```
M_j = sum_{p,q} w_p w_q integral_{I_p cap I_q} W_j(t)dt
      -2h sum_p w_p integral_{I_p} W_j(t)dt
      +h² integral W_j(t)dt.
```
Only |p-q|<h contributes to the ordered double sum. The weighting is strictly on the same two physical primes, not just an unsigned gap histogram.

**Midpoint replacement theorem.** Define a purely pair-correlation statistic
```
Q_j = sum_{p,q:|p-q|<h} w_p w_q (h-|p-q|) W_j((p+q-h)/2)
      -2h² sum_p w_p W_j(p-h/2) + h² integral W_j.
```
Then uniformly for integer j,
```
|M_j-Q_j| <= C_rho (1+j²) h^4 log²(4X)/X .
```
Proof: each overlap interval is symmetric about (p+q-h)/2, hence its first-order Taylor term vanishes exactly. For interval length ell, midpoint integral error <=||W_j''||infty ell³/24. The derivative norm is <=C'(rho)(1+j²)/X². Only O(X) integer positions p and O(h) integer positions q per p can have supports meeting the taper, and both weights <=log(4X). Sum the errors. The central single-prime term has the same upper order (one fewer h in the count, compensating h prefactor). This proves the estimate without a prime distribution hypothesis. The double sum handles both orders, including p=q. Terms outside the taper are zero, or obey the same bound if an interval intersects the taper.

At K=O(log²X), the uniform error is O_rho(X log^6X)=o(h³). In particular the following **conditional eventual Andrica theorem** uses only two-prime statistics:
- M0<=C h³ log²X (available in order of magnitude from RH through the ordinary Selberg variance; alternatively impose directly).
- max_{1<=j<ceil(2C log²X)} |Q_j| <= (1/4-o(1))h³, with enough margin to absorb the midpoint cost (e.g. h³/5).

Then every sufficiently large Andrica interval contains a prime. An explicit version requires constants for rho, the variance, and the pair statistic plus a finite prefix. The second condition is highly nontrivial and not supplied by RH or the usual fixed-shift Hardy–Littlewood conjecture. Neither is claimed to be proved here.

**Why this matters:** we have separated three distinct orders of information. The ordinary Selberg energy is the zero-frequency scalar; its polylog spatial modes are a retained named pair register; fourth moments require four actual primes. The new gate only reads a two-prime quadratic statistic and one linear correction, while retaining the location of the prospective gap. The half-edge/crossed-lattice analogy is exact at the level of a missing projected phase, not an assertion that arithmetic follows from the graph model.

Roots:
- [Phase-resolved prime-gap pulses/A203069](https://github.com/eliottcassidy2000/math/blob/1bf8bf41e0bb80e4bcfda4412ae80df61aca0863/research/heraclitus_A203069_phase_resolved_prime_gap_pulses_20261213.md): signed named phase, not a gap histogram.
- [Lonely-runner local deviation lemma](https://github.com/eliottcassidy2000/math/blob/1bf8bf41e0bb80e4bcfda4412ae80df61aca0863/04-computation/local_deviation_lemma_windowed_mn_klein.py): windowed harmonic separation.
- [Apex-arc Fejer kernel](https://github.com/eliottcassidy2000/math/blob/1bf8bf41e0bb80e4bcfda4412ae80df61aca0863/05-knowledge/results/apex_arc_fejer_kernel_klein.out): named phase support instead of total average.

Neményi's localized second-moment secondary error and Euler's variance-blindness construction fit naturally: the extra pair information prices an isolated coherent hole, rather than forcing an unrealistically small scalar variance. Next: use actual short-interval pair estimates to try to bound the centered Q_j, e.g. after telescoping the triangular displacement weights.
