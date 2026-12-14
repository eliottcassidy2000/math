# A genuine hidden-state model pays for the Gilbreath clock, even with real bias and approximate forecasts

The [cap-two zero-run formula](https://github.com/eliottcassidy2000/math/commit/b41e23e5f524e286ca9b9f4b5fcbec93c56c6ec8), [Euler's Fourier modes](https://github.com/eliottcassidy2000/abstract-structures/commit/28cbf937a93880d4e86cf165e3ef1a29ba878775), and [Hadamard's single-read Hankel rank](https://github.com/eliottcassidy2000/math/commit/15e0859b3c263a2cb5220ee3b873d71e65612c1a) separate linear-state rank from periodic prediction. Here positivity fills the irrational cases (even where a Fourier mode really vanishes) and handles approximation without requiring an exact survival histogram.

## One lag forces a real cycle in every homogeneous HMM

Fix lag s=2^r and P=2s. Let 0<p,q<1 denote input odd probability and probability of height two given an even input; q≠1/2. The probabilities of a height-two forecast in phases 0 and s differ by
```
                 delta = (1-p)^(s+1) |(1-2q) q|.
```
For ANY time-homogeneous finite-state HMM that assigns positive probability to every leading zero run: if its conditional height-two forecast at this single lag differs by strictly less than delta/2 uniformly for all sufficiently large n, the zero-symbol transition graph contains a strongly connected component whose period is divisible by P. Thus there are at least P states, even for real irrational q, and even if the model's zero-run probabilities have the wrong decay exponent. At equality in size the zero-symbol graph on its reachable states has exactly one directed P-cycle, possibly with nonconstant transition probabilities. This concerns actual stochastic hidden states, not just a deterministic table mapping n to forecast laws.

**Proof.** Let Q be the matrix of zero-symbol transitions. For a fixed future event, a model's conditional prediction is pi Q^n v / (pi Q^n 1), with 0≤v≤1. Let L be the least common multiple of periods of all nontrivial cyclic SCCs of Q (a positive scalar loop has period one). This ratio converges on every residue class of n mod L. Indeed on that class write pi' (Q^L)^k. The nonzero irreducible blocks of Q^L are primitive; restrict to states reachable under Q^L from pi'. Positive survival at arbitrary lengths ensures positive spectral radius rho in that restriction. On the spectral circle only the real root rho occurs; Jordan form gives an exponential times a polynomial plus exponentially smaller terms. The denominator has a nonzero leading polynomial: propagate positive mass into any accessible rho block, use its positive Perron eigenvectors, and lower-bound by c rho^k. The numerator's leading polynomial degree cannot exceed the denominator's because it is nonnegative and bounded by the denominator. The ratio therefore converges.

If no SCC period is divisible by P, the 2-adic valuation of L is ≤r. Take a common multiple J of L with v2(J)=r. Then the two sequences of lengths n=kLP and n+J are in the same residue class mod L, but have phases 0 and s mod P. Their target predictions differ by delta forever. A uniform error strictly below delta/2 contradicts convergence to the same value. A strongly connected component of period p has p nonempty cyclic classes. If the total size is P, period P forces singleton classes and exactly one successor in the zero graph. No rationality or spectral nonvanishing beyond the measured opposite phases is needed.

## Arbitrary histories: a robust polynomial lower bound also for randomized states

[Hadamard's deterministic-cover result](https://github.com/eliottcassidy2000/math/commit/6e24b7890ecc16780e9ba74c22de0a10573f78d4) gives Theta(1/epsilon) forecast codewords at a worst dyadic cut when p=1/2. Those codewords are not hidden states because a hidden model can mix them. At a dyadic cut N≥h, take all 2^h histories from old divided bits x∈{0,1}^h, remaining old bits zero, with the gate open. Query the first h future outputs, keep the event of no 1, and invert their triangular Pascal transform. The subprobability table so obtained is exactly c B_q^(tensor h), where c=(1-p)^h and B_q has first row (1−q,q), second row (q,1−q). The open gate's mass is charged once for the entire table.

Any model with rowwise total variation error ≤epsilon, even with time-dependent state kernels, gives a table A of rank ≤d if it uses d hidden states at the cut. Each row of the restricted table differs by at most 2epsilon in L1. The induced infinity norm of (B_q^(tensor h))^(-1) is |1−2q|^(-h), by the explicit 2×2 inverse and products of absolute row sums. If
```
              2 epsilon < ((1-p)|1−2q|)^h,
```
then the Neumann lemma makes A invertible: at least 2^h hidden states are necessary. For fair parity and q=1/4 this is order epsilon^(-1/2) at the worst cut; the stronger deterministic exponent one does not automatically follow for mixtures.

The threshold is sharp **for full rank of this subtable**: change only the decoded open-gate noise distribution by rescaling its even and odd parity parts to each have mass 1/2, at TV cost c|1−2q|^h/2 per row. The convolution table remains nonnegative and loses the all-coordinate Walsh eigenvector. This shows exactly where this rank argument stops; it does not construct a smaller approximate HMM for all observations.

## Transfer and scope

These are stochastic model bounds. On the prime side, [Hadamard's marked lag mismatch](https://github.com/eliottcassidy2000/math/commit/6ecf8a0a2cd11e698bfbc834a66c66a2b3578321) and [Gauss's weighted decoder](https://github.com/eliottcassidy2000/math/commit/ea7c6dd6d49fb659a2443164db457b46c9be591f) certify or price the deterministic parity gate. Gauss's [real one-defect windows](https://github.com/eliottcassidy2000/math/commit/cec775e6c3cc18cfd3f572420c3be499ae6a4dc1) prohibit replacing that marked test by a fixed finite wheel or by a marginal density. None of these facts supplies the actual cap or a uniformly adequate prime-side repair budget. The bounds above say why even an ostensibly small probabilistic emulator cannot substitute for the needed actual-prime joint input.
