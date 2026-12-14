# Cube-dominated extremes of the Erdős–Straus prime-power correction

The [joint local correction law](https://github.com/eliottcassidy2000/math/commit/56a97509f427c874e7ce68797ac65ed201111656) identifies the limiting correction vector after dividing each fixed-row integer count by its port constant and 3 to the power of the number of distinct factors. Its Gaussian coordinates are independent; its correction coordinates share local input residues. This note measures that dependence in the far upper tail of the **limiting correction law**.

Let R_1,…,R_k be those corrections for distinct fixed prime offsets, on any one fixed reduced input progression p≡1 mod M with 4|M. Put Z_i=log R_i and constants
```
c = log(7/3)/3,    A = 2π/sqrt(3).
```
As z→∞ with k fixed,
```
−log Pr(all Z_i ≥ z)
 = (kz/c) [log z + log log z − log(cA) − 1 + (2/3)log k + o(1)].
```
In particular the leading rate comes from **prime cubes**, not prime squares. The simultaneous tail divided by the product of its marginal tails is
```
exp[−(2k/(3c)) z log k + o(z)].
```
Thus independent Gaussian-scale fluctuations coexist with an explicit exponential penalty for simultaneous extreme multiplicity corrections. The order of limits matters: first take the limiting law at fixed ports, then z→∞. This is not uniform in the original prime range or in k.

## 1. The symmetric product after finitely many local sites

Discard temporarily the finitely many primes dividing 2M, a q_i, or a nonzero q_i−q_j. At every other prime l, nonunit correction factors in different rows are mutually exclusive. In any given row the probability of exact valuation a≥2 is l^(−a). Different prime sites are independent. Write h(a)=(2a+1)/3 for a≥2 and h(0)=h(1)=1. For the truncated-away-exceptional sum of log corrections, the cumulant of the common exponential tilt is exactly
```
K_k(s) = sum_l log[1 + k sum_{a≥2} (h(a)^s−1)/l^a].
```
All these moments exist. The finite excluded sites will be restored after the tail calculation.

## 2. One exponent dominates the saddle

For integers a≥2, log(h(a))/a is uniquely maximized at a=3. Its continuous derivative has the sign of 2a/(2a+1)−log((2a+1)/3), which is decreasing and already negative at four. Direct comparison settles two, three, and four. The maximum over all a≠3 is some c'<c. Put Y=exp(cs). Then
```
K_k(s) ~ sum_l log(1+k(Y/l)^3)
       ~ A k^(1/3) Y/log Y .
```
For the first equivalence, the deletion of the −1 inside the cubic term costs only O(1). For all other a≤s² apply log(1+u+v)≤log(1+u)+log(1+v) and sum over integers l≥2, obtaining O_k(a exp(c's)) per a by splitting at h(a)^(s/a). The tail a>s² is exponentially small in s² from h(a)^s l^(−a) summed over integers l≥2. The finitely excluded prime terms are O_k(log Y) for the cubic model. For the second equivalence, the prime number theorem on scaled compact intervals gives the integral of log(1+k/t³); the small and large t tails are controlled by the Chebyshev bound (split again at sqrt(Y) on the small side). The integral is k^(1/3) times its k=1 value, and integration by parts gives 3 times the integral of 1/(1+t³) over t>0, namely A.

## 3. A matching lower tail by tilting all rows together

Convex forward and backward secants and the cumulant asymptotic imply K_k'(s)/K_k(s)→c: first send s→∞ at fixed secant width, then shrink that width. Choose s so that K_k'(s)=k(z+z^(2/3)). This exists by strict convexity and divergence. The tilted law treats all k rows symmetrically, so every mean is z+z^(2/3). For each row its tilted variance is O_k(s^4 exp(cs)) or better. Indeed cut each site's valuation at s². For the retained events the squared log weight is O(log² s), and the sum of their tilted probabilities is bounded by summing min(1,k(h(a)^(s/a)/l)^a) over l and 2≤a≤s², hence O_k(s² exp(cs)); the discarded events have negligible total tilted second moment. Site independence then bounds the variance.

Writing u=cs, the saddle relation gives
```
u = log z + log log z − log(cA) + (2/3)log k + o(1),
K_k(s) = (k/c)z (1+o(1)).
```
The variance is o(z^(4/3)). Therefore under the tilt, simultaneously all row logs lie in [z,z+2z^(2/3)] with probability 1−o(1). Undoing the tilt estimates the original probability below by exp(K_k(s)−sk(z+2z^(2/3)))(1−o(1)). Chernoff gives the matching upper bound exp(K_k(s)−skz); the difference in log scale is o(z).

Restore the finitely many omitted primes: all their log weights are nonnegative, and each has a doubly exponential upper tail because the valuation itself has a geometric tail and h is linear. Outside an event of probability exp(−z^2) or smaller their combined log contribution in each row is O(log z). Shifting all thresholds down by O(log z) changes the formula by o(z), proving the same expansion without exclusions. Subtract the k marginal rates to get the simultaneous-tail penalty.

The [Catalan gap-curve archive](https://github.com/eliottcassidy2000/math/commit/c48b6d59e191f5738d745af3539575cadf030854) is a reminder that the same leading invariant need not preserve finer arithmetic behavior; the actual consumed input here is the shared-site law and its exact mutually exclusive phase structure.
