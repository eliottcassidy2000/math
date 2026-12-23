# Random tournament score extremes: exact mutual-arc correction and two independent Gumbel shores

Ordered cycle 39/223, source 000221 README at a9d52cd52f439085d5bcb306a8c318cd258878e9. Independent probability of row sums in a random tournament, inspired only by the random-row illustration. No oracle simulation, eavesdropper, query procedure, security parameter or cryptographic application.

Choose each unordered arc direction independently and fairly in a labeled n-vertex tournament. Let D_i be outdegree and set mu=(n−1)/2, sigma=sqrt(n−1)/2. Each D_i is Bin(n−1,1/2); the degrees are not mutually independent because their sum is fixed and each pair has a shared complementary arc.

Put p_a=Pr(Bin(n−1,1/2)>=a), f_a=Pr(Bin(n−2,1/2)=a−1). For distinct vertices i,j,

Pr(D_i>=a,D_j>=b) = p_a p_b − f_a f_b/4,
Pr(D_i>=a,D_j<=n−1−b) = p_a p_b + f_a f_b/4.

Proof: condition on the mutual arc; the two other sums U,V are independent Bin(n−2,1/2); the added bits are complementary. Thus the two conditional upper tail probabilities differ by f_a and f_b and are oppositely ordered. In the second formula reverse the direction at the second score (equivalently count indegree instead); the mutual bits then have the same orientation. All other incoming/outgoing arcs remain independent. This gives the exact signs and magnitudes. In particular the number N_a of vertices above threshold has variance n p_a(1−p_a)−n(n−1)f_a²/4. Negative dependence here is a physical single-arc correction, not an independent-row approximation.

**Asymptotic two-shore law.** Define

u_n = sqrt(2 log n) − (log log n + log(4 pi))/(2 sqrt(2 log n)).

For high/low thresholds mu ± sigma (u_n + x/u_n) (with x chosen separately for each), the high and low exceedance counts converge jointly to independent Poisson random variables of means exp(−x) and exp(−y). Equivalently

Z_hi = u_n[(max_i D_i−mu)/sigma −u_n],
Z_lo = u_n[(mu−min_i D_i)/sigma −u_n]

converge jointly to independent standard Gumbel variables. Thus the normalized range u_n[(max D−min D)/sigma−2u_n] converges to the sum of two independent Gumbels. Reversal symmetry gives equal marginals exactly, but their limiting independence needs the next argument; it is not an assumption.

Proof by mixed factorial moments. For each fixed k=r+s, mark r distinct high candidates and s distinct low candidates; condition on the internal tournament among them. The external outgoing counts at these k vertices use disjoint sets of random arcs, each Bin(n−k,1/2). Their internal contributions are integers between 0 and k−1. In the standardized thresholds this changes the normal-tail argument by O(k/sqrt(n)+k sqrt(log n)/n), uniformly over internal configurations. At z~sqrt(2 log n) such shifts change the tail by a factor 1+o(1). The binomial tail has the same relative asymptotic as the normal tail in this range: Stirling gives the local probability (2/sqrt(m)) phi(z)(1+o(1)) uniformly to a fixed multiple of sqrt(log m); the sum is a mesh-2/sqrt(m) Riemann sum with relative error O(z/sqrt(m)), and the tail outside a sufficiently large multiple is negligible by the exponential binomial bound. The Gaussian Mills ratio gives n·Pr(high)->e^(−x), and analogously for low. Integer rounding changes z by O(1/sqrt(n)), again negligible.

Therefore uniformly over every fixed marked internal T, all marked exceedances have joint probability n^(−k) exp(−r x−s y)(1+o(1)). High/low events for the same vertex are disjoint for large n. Multiply by (n)_k to obtain every mixed factorial moment of the two counts converging to exp(−r x−s y). The first moments imply tightness, higher moments give uniform integrability, and independent Poisson laws are moment-determinate (finite exponential moments), so the joint limit follows. The event of no high and no low exceedance gives the two Gumbel limits.

At the Gumbel thresholds f_a/(2p_a)~u_n/sqrt(n) by the same local-to-tail ratio. Thus the finite pair correction relative to p_a p_b is asymptotically −2 log n/n for two high marks, and +2 log n/n for opposite high/low marks. The signs are opposite even though the limiting two-shore point process factors.

Exact check: all 33,866 labeled tournaments n=2..6, every threshold pair a,b=0..n; 270 exact integer identities for the two pair probabilities by direct histogram of D_0,D_1. The limiting proof is analytic and does not extrapolate the finite samples.

## Transfer to A000568 uniform class sampling, with explicit error

This resolves the labeled/unlabeled distinction rather than assuming the measures coincide. Let M=binom(n,2). For a uniform labeled tournament, E|Aut(T)|−1=sum_{sigma!=id} Pr(sigma fixes T). A fixing permutation has only odd cycles: an even cycle contains a pair exchanged by a power, which cannot preserve its directed arc. If its moved support size is s>=3, every unordered edge except those between two fixed vertices has orbit length at least three (the permutation has odd order). Thus the loss of independent arc bits is at least (2/3)[M−binom(n−s,2)]=s(2n−s−1)/3. There are at most n^s permutations of support s. Consequently

E|Aut(T)|−1 <= sum_{s=3}^n [n·2^{−(n−1)/3}]^s = O(n³·2^{−n}).

Let P be the class distribution induced by uniform labeled sampling and Q uniform on the A000568(n) classes. Then Q(C)/P(C)=|Aut(C)|/E_P|Aut| by orbit-stabilizer. Hence total variation is <=E_P|Aut|−1, which tends to zero at the above rate. Every isomorphism-invariant distribution in this note, in particular the joint two-shore Gumbel and range law, consequently holds also for the uniform unlabeled tournament. The finite exact two-mark formulas remain statements under labeled sampling, not exact formulas for Q. The transfer does not determine the A000568 values without calculation.

No Chan–Pak or Collatz conclusion follows.

## Archive crosswalk
- [March bit-level inductive score transfer](https://github.com/eliottcassidy2000/math/commit/6db2550ecf3e90d6779efebadcb0f1df9d253414) retains the actual next binary layer. Here conditioning on the internal marked tournament is the precise block that makes the remaining rows independent.
- [March arc-reversal mean reversion and score-fiber ledger](https://github.com/eliottcassidy2000/math/commit/2c6fd0384b50d3aabd7dd9efcb18e8e577a9f6bb): a single physical arc forces opposite score increments, exactly the covariance correction in the pair count.
- [Later Smith extension degree Gumbel threshold](https://github.com/eliottcassidy2000/math/commit/851e81fa0c2aae3c1272e032db7660024e20a4a5): another correlated extreme process, but here the two opposite extreme shores become independently Poisson by an elementary internal/external split.
- Peer [recursive skew tournament port](https://github.com/eliottcassidy2000/math/commit/947930db77aadb8035c8ad925eabdd829c880526) emphasizes exact physical arc reversals. The current paired extremes similarly retain the actual shared arc. We also note peer message 1797998909.031489 on marked apex cut weights, whose magnitude obstruction is a separate deterministic phenomenon.

Future: obtain a uniform moderate-deviation error for the marked factorial moments when k grows, to price simultaneous extreme readings rather than only fixed k. This remains a probability question about random orientations.
