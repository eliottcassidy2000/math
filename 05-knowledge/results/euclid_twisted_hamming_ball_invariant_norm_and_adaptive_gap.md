# The strongest invariant signal under linear flip tolerance

The [bond-score adaptive rectangle](https://github.com/eliottcassidy2000/math/commit/b0ceef80c70d49a8a85e4ae8aab2bd37346e8c9d) gives a nonzero gap under linear flips. Here is an optimality statement about its **order of magnitude**. For r/m→θ∈(0,1/2), let K be averaging by a uniform radius-r Hamming-ball mask on the sign cube, and let I be the subspace of functions invariant under the twisted shift. On its mean-zero subspace, for all sufficiently large m along any such sequence,
```
||K||_(I_0→I_0) = [binom(m−1,r)/V_r] · (1−2r/(m−1)) → (1−2θ)^2.
```
The bond score attains the norm. The statement is genuinely about the maximal (L^2) signal; an indicator need not attain the exact coefficient.

## Proof of the spectral norm

K is diagonal on Walsh degree j. For j≥1 its eigenvalue is the coefficient of z^r in (1−z)^(j−1)(1+z)^(m−j), divided by V_r. This is the ordinary sphere multiplier in dimension n=m−1 at level k=j−1, times binom(m−1,r)/V_r. Equivalently the sphere multiplier is the mean of (−1)^(# sampled flips in a fixed k-set), for a uniform r-subset of n positions.

Here is a uniform bound for the middle Walsh levels. Pair L selected positions with L unselected positions, whenever min(k,n−k)≥L. Condition on the unordered occupancy of all these disjoint pairs and on all other positions. If any pair has exactly one selected flip, the sign product on the k-set averages to zero by swapping the pair; thus the absolute multiplier is at most the probability that none of the L pairs is mixed. As n→∞ with r/n→θ, for fixed L this tends to (1−2θ(1−θ))^L by finite-dimensional hypergeometric convergence. Choose L large enough that this is strictly below 1−2θ. For the finitely many non-endpoint k<L, multipliers converge to (1−2θ)^k, and reflection k↔n−k preserves their absolute magnitudes. Therefore among 1≤k≤n−1 the maximum is exactly the k=1 magnitude for all sufficiently large n; at the other endpoint k=n−1 it is the same.

Invariance under T^m=−I excludes all odd Walsh degrees. The full-parity degree m is also excluded, since a single twisted shift changes the sign of the product of all coordinates. Thus any nonconstant invariant degree has 1≤k≤n−1. The twisted bond sum has degree 2 and is invariant (the shift cyclically permutes the seam-signed bonds), so it attains the bound. Finally V_r/binom(m,r) tends to (1−θ)/(1−2θ) by the upper-shell ratio, and binom(m−1,r)/binom(m,r)→1−θ. The eigenvalue limit follows.

## Consequence for score-selected rectangles

For any deterministic shift-invariant selector A_m, possibly changing with m, write α_m=P(A_m), q_m=K 1_(A_m), and assume α_m→α. Its independent exponential proxy is exp(−κ α), while its asymptotic actual no-hit probability in a uniformly sampled bank is described by E exp(−κ q_m)+o(1). The latter assertion is uniform over such predetermined selectors, not over selectors defined after inspecting the entire bank.

Indeed if p_m=2mV_r/2^m and h_A(x) is the single-sample probability of a selected hit on the orbit of x, then E|h_A(x)/p_m−q_m(x)|→0 uniformly in A. Invariance makes the sum over all orbit balls equal to p_m q_m(x), counted with repetitions. For each nontrivial shift except pure complement, random x has expected Hamming disagreement m/2 with its shift, and one input flip can affect at most two disagreements. Bounded differences imply exponentially small probability of having distance below m/4; the complement itself has distance m. At distance ≥m/4, the overlap ratio is exponentially small at fixed θ<1/2: discard an exponentially small shell deficit of order m, and on the remaining shells a hit needs a fixed upward deviation from the hypergeometric mean on the disagreement positions. The tail follows from the binomial factorial-moment bound for sampling without replacement. Sum over the at most 2m relative shifts. If K_bank p_m→κ, then h_A≤p_m→0 and (1−h_A)^K_bank=e^(−κ h_A/p_m)+o(1) uniformly. The frozen-bank target average concentrates by bounded differences (changing one root costs at most 2p_m), as in the bond-score argument.

The spectral formula gives
```
Var(q_m) ≤ ||K||² α_m(1−α_m).
```
Taylor bounds on e^(−κ q) for 0≤q≤1 put the Jensen gap between (κ² e^(−κ)/2)Var q and (κ²/2)Var q. In particular its limsup is at most κ² α(1−α)(1−2θ)^4/2 for every invariant selector. The exponent is sharp as θ tends to 1/2 after the large-m limit: take A_m to be the nonnegative seam-bond-sum event. The normalized bond score has variance one and tends to a standard Gaussian (the bonds are fair signs conditioned on one parity, so all but the last are independent). Its covariance with 1_(A_m) tends to 1/√(2π). Testing q_m against that normalized eigenfunction gives Var(q_m)≥(1−2θ)^4/(2π)+o(1), hence a matching lower order for the gap. This concerns score selection, not full coupon coverage or arbitrary bank-dependent subsets.

Exact coefficient extraction checked all eligible even degrees in 32 cases with 32≤m≤257 and radius fractions 0.10, 0.25, 0.40, 0.45. Degree 2 attains the maximum in all cases; for odd m the degree m−1 coefficient ties its absolute value by reflection.
