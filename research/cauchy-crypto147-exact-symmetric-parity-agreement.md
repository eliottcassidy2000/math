# Exact fair-input parity agreement frontier for symmetric threshold layers

Crypto cycle 000147 (188/223). Read [source README](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000147-parity-threshold-circuit-size) and actual tex/parity.tex construction. Extends the peer's [exact symmetric mixed-radix capacity](https://github.com/eliottcassidy2000/math/commit/09a7a421a7f3e7803b7e41b98f24ddaccc5d3271) and [equal-weight parity tariff](https://github.com/eliottcassidy2000/math/commit/889d7f313ecb472033f9a5e23eb7f6c9594d6912) from zero error to *every* fair-input agreement level. The model is explicitly restricted to equal coefficients on all n original bits within each gate, arbitrary earlier-gate coefficients and skip connections, L earlier layers of widths m_i and one last threshold. Original bits are independent fair bits.

Let P=product_i(m_i+1), J=min(n,2P-1). Let B_J be the sum of the J largest coefficients of (1+z)^(n-1), with B_0=0. Then the largest possible agreement with parity is exactly

    1/2 + B_J / 2^n.

In particular the exact zero-error result is its saturated endpoint. This is not a lower bound for unequal input weights.

## Upper bound and sharpness

Write k for Hamming weight. On every interval of integer counts where prior outputs are fixed, each gate in the next layer changes at most once: it sees a single affine function of k. The first L layers together define at most P intervals; the last threshold divides each at most once. Therefore the predicted bit changes along at most 2P-1 adjacent count pairs. Let s_k in {+1,-1} be its predicted sign and let T be its transition set. The signed correct-minus-wrong mass (before division by 2^n) is

    sum_(k=0..n) s_k (-1)^k binom(n,k)
      = sum_(k=0..n-1) (s_k-s_(k+1)) (-1)^k binom(n-1,k)
      <= 2 B_J.

Indeed the alternating partial binomial sum through k is (-1)^k binom(n-1,k), by Pascal's identity; the full alternating sum is zero for n>=1. Summation by parts gives the displayed expression. Each nonzero difference has absolute value 2 and at most J occur.

The J largest binomial coefficients can be chosen as one consecutive central interval a,...,a+J-1, by symmetry and unimodality. Predict the true parity on integer counts a,...,a+J and hold the value constant on either tail. All J differences then achieve the same positive sign in the weighted sum. For J=n the peer's exact digit circuit implements parity. Otherwise J=2P-1 and this clipped alternating band has an exact construction at the stated widths: decode floor((k-a)/2) in mixed radix b_i=m_i+1 using thermometer comparisons of k-a minus the weighted previous digits, with place values 2 product_(j>i)b_j. Within the band the digits are exact and the final residual is 0/1. Below a all previous comparisons are zero, so the last threshold sees a negative residual; above a+2P-1 all previous digits saturate, so the residual is at least 1. The last threshold therefore gives the clipped band, complementing its sign if a is odd. This uses no extra clipping gate. It proves the equality, not just an upper bound.

## Exact width budget and asymptotic transition

For total M earlier gates, the largest product is obtained by widths differing by at most one, since moving one gate from a width at least two larger to a smaller width increases (m_i+1)(m_j+1). With q=floor(M/L), b=M mod L, it equals (q+1)^(L-b)(q+2)^b. Thus substitute in the exact agreement formula and choose the smallest M meeting a requested accuracy, adding one output gate. Enforce M>=L if every earlier layer must be nonempty.

For P/sqrt(n) -> c in [0,infinity), the accuracy tends to Phi(2c), because J~2P and the central J binomial coefficients have total probability tending to 2Phi(2c)-1 under Bin(n-1,1/2). If P/sqrt(n)->infinity agreement tends to one. For fixed target alpha in (1/2,1), the product budget is asymptotically (Phi^-1(alpha)/2)sqrt(n), giving the exact leading constant in the square-root counting heuristic. For fixed L, optimal total earlier gates is asymptotic to L(P_target)^(1/L), from the balanced product formula.

Example: n=999 and three earlier layers. Exact accuracy: M=5 (P=18) gives .8660532361; M=6 (P=27) gives .9533205934; M=7 (P=36) gives .9877191472; M=8 (P=48) gives .9986903108. Therefore 90% and 95% agreement each need exactly seven total gates in this model, 99% needs nine; exact parity needs 22, not the source's illustrative 28.

## Exact computational replay

For n=1,...,14 enumerate every binary sign sequence on the n+1 counts, compute its weighted score using binom(n,k), and classify by its number of adjacent transitions. For each J between 0 and n take the best score over at most J transitions and compare with 2^(n-1)+B_J. All 65,532 sign sequences checked; every frontier agrees. Also evaluate the n=999 coefficients by successive fair binomial convolutions, avoiding large intermediate integers.

## Archive crosswalk

* [Session124 coded square-sum mixed-radix rays](https://github.com/eliottcassidy2000/math/commit/4338480c37b6371c6c72c81950e0bf2c0f975970) uses multiplicative product of radices to price guaranteed prefix extensions. Here the product prices distinguishable integer count intervals, and a central band, rather than a whole prefix, gives the optimal probabilistic coverage.
* [Gilbreath crown central-binomial rung](https://github.com/eliottcassidy2000/math/commit/ee2fa757c924e37309b30dec3e602a32df20c9c5) selects a balanced versus corner capacity using binomial ratios. The present smoothing argument selects balanced layer widths, while Pascal summation identifies the central coefficient band.
* [Positive notch binomial threshold stability](https://github.com/eliottcassidy2000/abstract-structures/commit/969b45ec0f5867b7bbe1d9f4eebbdc60fc8205a7) has compulsory half-turn binomial weights for positive vanishing moment laws. Here the alternating binomial weights similarly telescope, but the optimized object is an accuracy bound across integer transitions, not a moment-zero clock.
* The two peer exact parity results linked above establish the saturated zero-error endpoint independently; the new ingredient is the exact finite agreement formula and the clipped mixed-radix realization at every width.

The weighted Pascal border is an exact finite analogue of bounding a Gilbreath wall by placing scarce comparison resources at sensitive positions. It does not supply a prime-adjacency constraint or prove Gilbreath, nor extend to arbitrary unequal input weights.
