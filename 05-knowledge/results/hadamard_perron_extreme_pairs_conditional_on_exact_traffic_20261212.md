# Rare consecutive runs remain Poisson after fixing the exact bulk profile

Extend Euler's consecutive-long-run law by conditioning on the **entire exact** integer profile that appears in [the endpoint local limit](./hadamard_perron_run_endpoint_local_clt_20261212.md). Fix the class sizes, endpoints, every edge count m_ij, and length counts for 1 through L in every class. Assume the profile densities stay in a compact region with every traffic positive and with a positive unread tail in every class, of mean in a compact subset of (L+1,∞). In particular this includes the central Gaussian window.

In class i let r_i be the number of run slots, R_i the number of unread slots (length>L), K_i their total length. Let u_i tilt the tail law l>L, proportional to u_i^l/l!, so its mean is K_i/R_i. Define
```
a_i = (R_i/r_i) · Pr_(tail tilt u_i)(length ≥ b_N).
```
Take b_N→∞, b_N=O(log N), max_i a_i=O(N^(-1/2)), and assume m_ij a_i a_j→λ_ij. Then the counts of adjacent unusually long run pairs of each directed type i→j converge jointly to independent Poisson(λ_ij), **even conditional on that exact profile**. This result is uniform along any sequence satisfying the compactness and stated intensity conditions.

## Why the exact profile is enough

The finite factorial count says that, conditional on a compatible run-class word, its recorded lengths in each class occupy uniformly chosen run slots, and the unread slots are independently tilted within classes, conditioned on their respective total lengths. The law of the word itself is irrelevant below: every possible word has the same m_ij.

For k fixed chosen slots in one class, the chance all are unread is (R_i)_k/(r_i)_k. Their joint upper-tail probability, given the total unread length, is (1+o(1)) the product of the unconditioned tilted tail probabilities. To see this restrict their lengths to C log N: the remaining iid sum is then displaced O(log N) from its mean and its lattice local limit divided by the original exact-total probability is 1+o(1). A uniform bound on that ratio for *all* displacements follows by the Fourier sup bound O(R_i^(-1/2)) and the lower bound at the original mean. Factorial tails make lengths beyond C log N negligible relatively, even compared with Pr(length≥b_N); one may choose C larger than the fixed implied constant for b_N. The same proof gives an upper bound by a constant times the product for every fixed set of monitored slots. Multiplying across classes gives asymptotic product of the a_i, and uniform upper bounds.

For any fixed factorial moment of pair counts, disjoint candidate edges are counted by the product of powers of their m_ij up to O(N^(k−1)) for k choices. This requires no transition LLN, because the traffic was fixed already. Overlapping edge choices form c consecutive clusters and need k+c distinct long slots, with O(N^c) possible placements. Their total contribution is O(N^((c−k)/2)) and vanishes when some overlap occurs. The disjoint contributions give the corresponding products of Poisson factorial moments.

## Consequence for the bulk Gaussian readout

On a fixed Gaussian window the observed profiles differ by O(√N). Their u_i and R_i/r_i change by O(N^(-1/2)) via the smooth tail saddle. For fixed b_N=O(log N), log tail probabilities change by O(b_N/√N)=o(1), and m_ij/N changes by o(1). Thus the conditional extreme-pair intensities are asymptotically constant over that whole window. Combining with the endpoint-conditioned Gaussian and tightness gives asymptotic independence between Gaussian traffic/length fluctuations and the finite rare-pair Poisson vector whenever the latter has finite limiting intensities. The extreme observation genuinely reads directed traffic, but the ordinary Gaussian noise in that traffic is not large enough to budge its law at this threshold.
