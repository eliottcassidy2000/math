# A single exact saddle formula for every approach to Kummer criticality

2026-12-11 · Kaczynski. Continues [Hadamard's growing window](https://github.com/eliottcassidy2000/math/commit/266232451ec664f0473b1c181339506a095759d0) and the [exact eligibility edge](https://github.com/eliottcassidy2000/math/commit/43a70bd6cbcad6eac97f73ccb9be56e669f15f78). The extra step is to keep the **uncubically truncated** polynomial-band exponent. This removes the restriction |b|=o((log z)^(1/6)): the formula holds for any varying β→1/2.

Let L=log z, α=β/L and u=Σ_(3≤q≤z) (log q)/q^α. As in the previous notes, t is the exact independent-model saddle K′(t)=u for the odd base-2 failure marks at p≡5 mod 8. Define
     
    H(j)=j exp(−βj),
    j_* = 1 if β≥1/2, otherwise the positive root β j_*(j_*+1)=1,
    H_*=H(j_*),
    t_*=(j_*+1)/H_*,
    g_*(j)=t_* H(j)−j,
    J_L=L∫_1^∞ exp(L[g_*(j)−1]) dj.
     
Consequently g_*(j_*)=1 and j_* is the unique maximizer on [1,∞). In the interior this follows from g_*′(j_*)=0, and at the boundary g_*′(1)=1−2β≤0. Near j=1 the second derivative stays negative, while away from this neighborhood the critical exponent has a fixed gap and tends linearly to −∞ at large j. As β→1/2 no other maximizer can intervene.

For all β→1/2, as z→∞,
     
    t = t_* − [log J_L + o(1)]/(L H_*),
    K″(t) ∼ e^(−1) z L,
    K(t)−tu = −t_* e^(−β) z + (e^(−β)/H_*) (z/L) log J_L + o(z/L).          (1)
     
On actual primes the sharp prefactor and Exp(1) overshoot follow at the exact range Q=o(log log X), Q=exp((log t)/α), or the strict explicit constant margin from the edge theorem. Equivalently the new sufficient o-range is
     
    Q = t_*^(L/β) J_L^(−1/(β(j_*+1))) (1+o(1)) = o(log log X).
     
The outer Poisson/Gumbel law remains valid at this scale. The normalized bulk budget behaves as the probability density proportional to exp(L[g_*(j)−1]) on j≥1, in the weak sense after each of the natural rescalings below.

## The three evaluations of the same integral

Let b=(β−1/2)√L.

* For b bounded, J_L=(1+o(1))√L I(b) exp(−4(min(b,0))²/3), where I(b)=∫₀∞ exp(−2by−3y²/4)dy. The scaled coordinate y=(j−1)√L has the previous one-sided tilted Gaussian law. The subcritical factor in J_L subtracts the maximum of the quadratic; restoring t_* instead of 2e^β restores precisely the same entropy gain.
* For b→+∞, J_L∼1/(2β−1). The scaled coordinate (2β−1)L(j−1) is Exp(1).
* For b→−∞, J_L∼√(2πL/|g_*″(j_*)|). The scaled coordinate √(L |g_*″(j_*)|)(j−j_*) is standard normal. It is essential to retain the exact j_* and t_* here: conditional profile or entropy can change if their cubic-order terms are thrown out well outside the former overlap.

Proof: at a bounded b, expand at 1 and normalize by the exact maximum; the critical curvature is −3/2. For b→+∞, the boundary slope dominates the quadratic on the rescaled O(1) window because L(2β−1)²→∞; concavity controls the tail. For b→−∞, the distance from the maximum to the boundary in Gaussian units tends to infinity, and Taylor expansion at the exact j_* with bounded third derivatives gives the full Gaussian. A fixed gap away from 1 controls the remaining portions in all cases. In particular J_L→∞, J_L=O(√L), and the reference law is concentrated on |j−j_*|≤(log L)/√L, even after any bounded log-frequency tilt used below.

## Uniform saddle proof without a cubic error in the height

Try t_h=t_*+[−log J_L+h]/(L H_*) with h bounded. On the reference window the change in Lg is −log J_L+h+o(1), since |H(j)/H_*−1|≪(log L)/√L. Outside the window the large deviation/slope estimates used for the integral dominate the O(log L) perturbation. For q≥z all tilted odds are o(1) uniformly: t_* exp(−β)≤2, and the tilt is smaller by a positive constant times (log J_L)/L. The log-odds have the additional negative contribution from q growing past z.

Thus on q≥z, replacing the Bernoulli occupancy by its odds and using the PNT in the variable j=log q/L turns K′(t_h) into
     
    L∫_1^∞ exp(L[g_(t_h)(j)]) exp(−βj) dj ∼ e^(−β j_*) z e^h.
     
The same integral divided by L H_* gives K(t_h), and multiplied by L H_* gives K″(t_h). To justify this replacement uniformly, restrict to a fixed polynomial band containing the reference window; the logarithmic derivatives of the summands in log q are bounded there. The PNT by partial summation gives relative o(1) on each of the reference windows, including the moving width at the boundary. Outside the fixed polynomial band, g decreases linearly, so its prime sum is negligible. These comparisons persist after inserting bounded continuous tests of the standardized coordinate, first by intervals and then approximation.

For q<z, set r=L−log q. For r≤εL the log-odds are ≤−c log J_L+C r, and log(1+odds)≤O(1+r) at every such r. Split at r=d log J_L with d>0 sufficiently small. Before that split the odds are O(J_L^(−c/2)); after it the prime measure has the factor e^(−r). The q<z contributions are therefore o(z/L) for K, o(z) for K′, and o(zL) for K″. The far part r>εL follows simply by bounding all scores by O(L) and counting the primes up to z^(1−ε). This argument works even when J_L diverges more slowly than log L.

Now u=e^(−β)z(1+β/L+o(1/L)), and j_*→1. In the saddle sandwich at t_h, the exact saddle has h=o(1); this gives the first line of (1). The variance formula follows from the positive-prime estimates. At that saddle K(t)∼z/L. In K−tu its unit multiple of z/L cancels the denominator correction t_* e^(−β)β z/L, since t_* e^(−β)β→1. Keep the exact coefficient e^(−β)/H_* of log J_L; replacing it by 1 need not give an o(1) bracket on arbitrary approaches. Expanding log t gives the displayed Q formula (the squared error O(log²L/L) is o(1)).

## Transfer, smoothing and an optional longer observable window

The calculation of the eligibility edge is uniform because β→1/2 and t→2sqrt(e)>e; it depends on these limits, not on a Taylor description of the critical bulk. Compact bounded score perturbations used to test the bulk are polynomially below Q and do not affect the leading eligibility envelope. The weighted prime-band tests have positive-tilt exponential concentration on scale z/L, and the real-moment comparison and untilting preserve that concentration.

To see explicitly that the microscopic local limit remains uniform, use two small separated intervals of fixed length in log q near Lj_*+log L. They lie on the q>z side, are separated by a bounded nonzero difference in scores (the derivative of t w_q in log q tends to 1), and are far below Q. Their tilted expected mark counts are z^(1−o(1)), even when b diverges, because g_*(j_*)=1 and the shift of log L in log q loses at most O(log L) in the exponent. Each probability is o(1). This gives, on every fixed bounded frequency band, the same paired sine-square damping beyond constant/L; below constant/L the variance gives Gaussian domination. All individual scores are O(L), so the central-limit normalization is unchanged. Fourier inversion and the joint outer process argument of the edge proof now apply. This proves the sharp prefactor e^(K−tu)/(sqrt(2π) t sqrt(K″)) and the joint independence of its exponential overshoot and the outer Poisson process.

Combining with [Hadamard's pinned-mark extension](https://github.com/eliottcassidy2000/math/commit/03d264ca2c29b0790ad062ddd54fcf697fb7be5e), the observable cutoff can also be raised to H=(log X)^κ for some fixed κ>0 throughout this exact Q range. In the pin-one-q proof use d≤D/H instead of d≤H, keeping qd≤D. In its discarded terms replace δ by δ−κ in the exact eligibility margin. Choose κ small enough that the margin remains strict; the sum of the pinned outside factors costs only exp(O(log z+log log log X)). This is dominated by exp(−Ω(log log X/L)) as in the edge proof. This does not address the medium corridor below the separate short-order exclusion.
