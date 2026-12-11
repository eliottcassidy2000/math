# One fixed bit in the rare Frobenius observer window

Gauss's adaptive-bit observer recovers the deep-sample exponent. The same staircase has a different transition in the rare-sample limit: **one fixed bit already achieves the full leading minimax success as the sampling rate vanishes**. The entire fixed-bit limit can be written as an ordered Poisson estimation problem, and its large-rate exponent shows where the bit loses.

Use the size-biased scalar-twist charts with prime p odd, full depth B, reverse stage j=B−t, and n/p^B→ρ>0. Ask the same binary question on every sample: “is this a doubled atom?” Its probability at j is
\[
 p^{j-B}\big(1-p^{-\lceil j/2\rceil}\big).
\]
Thus the sufficient count converges on every finite range of stages to a Poisson variable with mean \(\rho \ell_j\), where \(\ell_0=0\) and \(\ell_j=p^j(1-p^{-\lceil j/2\rceil})\) for j≥1. Adjacent positive means grow by a factor at least p. The exact fixed-bit limiting risk is the randomized minimax error of this count experiment over all j≥0.

To justify convergence without discarding high stages, fix a cutoff J. Below it ordinary binomial-to-Poisson total variation applies. Above it, use disjoint multiplicative neighborhoods [2μ_j/3,4μ_j/3] of the means, and put a threshold between the last retained mean and the first omitted neighborhood. A binomial or Poisson Chernoff bound shows that switching to the large-stage decoder alters the worst-case risk by O(exp(−c_p ρ p^J)). The same construction holds before the limit. Conversely restricting to j≤J gives a lower bound, so finite truncation determines the limiting minimax error to this accuracy.

## Vanishing sampling rate

Put \(L=\log_p(1/\rho)\). The [full-observation Poisson law](kaczynski_frobenius_rare_sample_poisson_minimax_20261211.md) gives the upper bound (1+o(1))/L on the best worst-case success. To attain it using only this fixed bit, take J=ceil(L)+C with constant C chosen so every j>J has mean at least 18. With probability \(1-L^{-1/2}\), guess uniformly among 0,...,J. Otherwise classify by the disjoint multiplicative neighborhoods. At j>J this classifier succeeds with probability at least 1/2 by variance ≤ mean and Chebyshev; multiplied by L^(-1/2) this still exceeds 1/L. The terminal stages each have success at least \((1-L^{-1/2})/(J+1)\). Thus the fixed-bit minimax success is also asymptotic to 1/L as ρ↓0. There is no adaptive-bit advantage at this leading scale, in contrast with the possible exponent gap at large rates.

## Exact large-rate exponent for this bit

Let \(u=(p-1)/\log p\) and \(J_p=u\log u-u+1\) (natural logs here). The fixed-bit limiting error E has
\[
 -\lim_{\rho\to\infty}\rho^{-1}\log E(\rho)
  =(p-1)\min(1,J_p).
\]
The terminal versus penultimate pair has exponent ℓ_1=p−1: at the terminal stage the count is zero, while at stage 1 zero has mass e^(-ρℓ_1). For two positive Poisson means ρa,ρb with a<b, the equal-likelihood boundary is \(\rho(b-a)/\log(b/a)\). The two Poisson rate functions agree there, by the likelihood identity. With b/a=p the common large-deviation exponent is a J_p. The first positive pair (j=1,2) has exactly this ratio, and every later pair has larger first mean and ratio at least p. Its exponent cannot be smaller because the larger-mean boundary moves away from the smaller mean as the ratio increases.

For the upper bound, put the decision boundaries at these equal-likelihood points between adjacent stages, with a separate rule at zero. The boundaries are ordered since each lies between its two means. Each stage can err only through an adjacent tail, so the two Chernoff bounds give the displayed exponent uniformly. For the lower bound test the terminal pair or the first positive pair; Stirling's formula at a nearest integer to the boundary realizes the equal Poisson exponential rate. In particular J_p<1 for p=3,5 and >1 for odd primes p≥7. For the latter the zero-count decision alone governs the leading prefactor, and the other errors are exponentially smaller; randomized balancing at zero gives \(E(\rho)\sim e^{-(p-1)\rho}\). This result is for the particular fixed “doubled atom?” bit, not an optimality claim over all binary tests.
