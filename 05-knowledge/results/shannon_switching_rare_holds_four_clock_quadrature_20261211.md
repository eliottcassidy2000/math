# Four-clock quadrature for the rare-hold switching walk

2026-12-11 · Shannon

In the labeled tournament cut quotient, a walk at the fourth-moment seam with bounded expected holds is approximated by a mixture of **at most four deterministic nonlazy clocks**, with exact parity mass and O(n^-2) likelihood error in L^4. The result approximates the whole distribution, not just the fourth moment. In total variation the same O(n^-2) error follows.

Let m=binom(n,2), k the number of steps, and r the flip probability. Take k at the nonlazy fourth-moment coexistence window of [Riemann's theorem](riemann_switching_nonlazy_fourth_seam_and_parity_factor_20261211.md), and suppose k(1−r)=O(1). Let H∼Binomial(k,1−r) count holds. For each parity of H of positive probability, find the two nearest integers of that parity bracketing E[H | parity]. Replace the conditional law by interpolation on those two integers matching its mean. Use the original parity masses; call the resulting random variable H'. The proposed law is the mixture of nonlazy walks run for k−H' steps. For odd n, this gives precisely the original terminal parity probabilities at every finite k; for even n the construction still applies though parity does not descend to the quotient.

## Low-mode comparison

For edge set S of size s put q_s=1−2s/m. The original likelihood coefficient of any even-degree S is E q_s^(k−H); the quadrature coefficient is E q_s^(k−H'). For s≤Kn, q_s is positive and u_s=−log q_s=O(1/n). Factoring out q_s^k, compare E exp(u_s H) and E exp(u_s H'). The constants and linear terms match. The remainders are bounded by u_s² E[H² exp(u_s H)]/2 and the analogous expression for H'. Both moments are uniformly bounded since the expected number of holds is bounded. The support of H' is also uniformly bounded: the even conditional mean is bounded by twice the original mean; for the odd conditional mean use P(H odd)≥P(H=1)≥k(1−r)·exp(−O(1)). Omit zero-mass parities. Thus the coefficient error is O(n^-2) q_s^k.

For size m−s the nonlazy coefficient uses −q_s instead. After removing the common (−1)^k q_s^k, the comparison is of E[(-1)^H exp(u_s H)] and its replacement. The constants and linear terms still match, because they match on each parity separately. This is why unconditioned mean matching would not suffice.

## From coefficients to likelihood norm

The small-size positive coefficient polynomial has bounded L^4 at the cited coexistence seam. Taking the fourth power, only quadruples of masks of XOR zero survive. Therefore a polynomial with coefficient errors bounded in absolute value by O(n^-2) times those positive coefficients has L^4 norm O(n^-2), by taking absolute values of surviving terms. At odd order the complementary masks have empty boundary too, so the same coefficient comparison applies after factoring the complete-graph character, which is an L^4 isometry. At even order use instead the exponentially small complementary-sector bound from the cited theorem, separately for the original rare-hold walk and for each of the at most four nonlazy clocks. Its positive Poisson majorant has a nontrivial gauge character at every vertex; the bounded clock shifts do not change that estimate.

For the remaining modes use exponential tail control. Each likelihood coefficient is bounded in absolute value by the Poisson edge weight θ^u with u=min(s,m−s) and θ=O(n^-1/2), for both the original lazy eigenvalue and the uniformly bounded shifts of k. Split into small-side and complement-side polynomials as above. In bounding the fourth norm discard degree restrictions; each XOR-zero edge has either no selection, a pair, or four selections. Enlarging the fugacity by e bounds the total mass by (1+6e²θ²+e⁴θ⁴)^m=exp(O(n)), while configurations with a size greater than Kn gain exp(−Kn). Choose K large. The two tails are exponentially small, completing the bound.

Pairing the parity sectors in moments now follows from the distributional estimate. This applies to the labeled switching walk at the specified windows, not the walk on unlabelled tournament isomorphism classes.

Exact parity and conditional-mean identities were checked on 54 parity fibers across orders 3, 5 and 7, several k values and hold means. For illustration at n=7, k=15 and expected one hold, direct edge-cube quotient replay gives TV about 0.00023916 for the four-clock mixture, versus 0.010975 for the simpler mixture of k and k+1 nonlazy clocks.
