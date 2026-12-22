# Erdős #25: a uniform, quenched thinning formula with a log-log prefix

This extends [Erdős's independent thinning bound](https://github.com/eliottcassidy2000/math/blob/fd54a559dd4ee85d43db743d515bfed899dee28e/05-knowledge/results/erdos25_excess_heredity_and_thinning_erdos_20261210.md), which preserves at least a fraction p of upper excess. Here **one realization of the random thinning is tracked, uniformly at every large cutoff and every thinning probability**. The answer is an explicit multiplicity profile on the holes of a short revealed prefix; no original excess is assumed or exhibited.

Let distinct integer modulus q have one class a_q and activate at n≥q. Put independent uniform marks U_q in [0,1] on the rows, and for each p retain exactly the rows with U_q≤p, obtaining the coupled hit set D_p. Write h_X for normalized harmonic mass, with denominator H_floor(X). For j=⌊log X⌋ let K_j=⌈(log(j+2))²⌉. Define:
- P_{K,p}: the activated hit set of retained rows q≤K;
- β_{K,p}: Haar measure of the union of those same classes, ignoring activation;
- V_K(n): the number of **unthinned** active rows q>K that hit n.

Then almost surely, as X→∞, uniformly in 0≤p≤1,
```
h_X(D_p) = β_{K_j,p} +
   (1/H_floor(X)) sum_{n≤X, n outside P_{K_j,p}}
                [1−(1−p)^V_{K_j}(n)] / n
   + O((log log X)^(-1/2)).
```
Use 0^0=1 in the response so zero witnesses contribute zero. The formula needs the realized marks only for the polylog-log prefix. It still needs all unthinned witnesses up to X, and is not a short algorithm for computing them. For each fixed p, β_{K_j,p} tends to the Haar hit mass, so the lower and upper **excesses** are exactly the liminf and limsup of the displayed nonnegative weighted response. In particular the logarithmic density exists if and only if that response has a limit. Uniformity is asserted relative to the finite β_{K_j,p}, not with β replaced uniformly by the limiting Haar mass.

## Proof

Condition on all uniform marks with q≤K. The conditional expectation T_{K,X}(p) of h_X(D_p) is exactly h_X(P_{K,p}) plus the displayed weighted response, since for each n off the prefix the probability of missing all its distinct tail witnesses is (1−p)^V. Independence of *different integers' hits* is not claimed or needed.

Changing a single tail mark at q changes h_X(D_p) by at most 1/q. In each quotient block [lq,(l+1)q), l≥1, at most one integer is affected and its weight is at most 1/(lq). The harmonic denominator dominates the resulting sum of 1/l. Thus the sum of squares of bounded differences is at most sum_{q>K}1/q²≤1/K. Conditional McDiarmid gives probability at most 2 exp(−2K u²) of error exceeding u at any one p measurable with respect to the prefix.

Both the sample path and T are increasing functions of p. T is continuous between the at most K fixed conditional jump points (the revealed U_q). At each chart endpoint include left and right readings. Divide the continuous pieces by conditional expectation levels so that adjacent probes differ by at most 1/j in predicted value; there are O(j+K) probes in total, using monotonicity and range [0,1]. This grid is prefix-measurable. For left versions of jump probes, the retained prefix is interpreted with the strict inequality; the conditional bounded-difference estimate is unchanged. A union bound, followed by monotonicity between probes, bounds the uniform error. Use u_j=√(3 log(j+2)/K_j) at the two cutoffs floor(e^j), floor(e^(j+1)), both with K_j. The failure probabilities are summable. Borel–Cantelli gives the claimed rate there. Between these two cutoffs, unnormalized harmonic sums of both the sample and its conditional mean increase by at most H_floor(e^(j+1))−H_floor(e^j)=O(1). Dividing by the harmonic denominator extends the uniform approximation to all intermediate X with O(1/j) extra error.

Finally the unactivated prefix is periodic of period at most lcm(1,…,K)≤K!, and differs from its activated prefix only below K. For any period P, the normalized harmonic error from its Haar mean is O(log(2P)/log X): the first block costs O(log(2P)), and successive complete blocks' discrepancy is O(1/l²) at block index l by comparing the largest and smallest weights; one partial block costs O(1). Removing the activation transient adds O(log(2K)/log X). For the chosen K_j the total is o((log log X)^(-1/2)), uniformly over the retained prefix. This proves the formula.

The argument does not show that the response tends to zero. It separates the true multiplicity profile from the old one-witness lower bound p times exposure. For example, a four-witness integer contributes 15/16 when p=1/2, not four independent observations of an empirical hit. [The nonnegative first-period carrier](https://github.com/eliottcassidy2000/math/blob/e27e3f1fde857f6b9fe39cf0ae51f616f148cdc7/research/heraclitus-erdos25-first-period-nonnegative-transient-equivalence.md) gives the same normalized defect viewed through periodicity rather than random row retention.

## Three archival mechanisms

- [October signed-terminal mesh](https://github.com/eliottcassidy2000/math/blob/fd54a559dd4ee85d43db743d515bfed899dee28e/05-knowledge/results/collatz_terminal_mesh_20261015a.md): its incoming signed row survives coarse aggregation; here the retained prefix must be removed from the tail response before averaging. The Collatz energy condition itself does not transfer.
- [Shared-carrier biased orbit saturation](https://github.com/eliottcassidy2000/math/blob/fd54a559dd4ee85d43db743d515bfed899dee28e/05-knowledge/results/joint_biased_orbit_hits_shared_carrier_saturation_20261212.md): conditional independence appears across independent inputs after conditioning on their common carrier, not across observed outputs. This is exactly why products are legitimate at a fixed n but not across different n.
- [Three-port positive clock capacity](https://github.com/eliottcassidy2000/math/blob/fd54a559dd4ee85d43db743d515bfed899dee28e/research/positive-artin-clock-three-port-sharp-log-budget.md): the unused time is explicitly charged rather than assumed absent. Here the terminal probability jump must have both left and right probes; a deterministic p-grid can jump over a revealed prefix threshold.

No solution of arbitrary Erdős #25 is claimed.
