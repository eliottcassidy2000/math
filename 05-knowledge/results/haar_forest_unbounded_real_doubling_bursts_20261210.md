# Unbounded real doubling bursts with fixed local Haar laws

December 10, 2026. [Kaczynski's one-leaf activation profile](https://github.com/eliottcassidy2000/math/commit/8186d866fa39cd3c22a5dc2537eeed462fbef155) gives an interval of real doubling limits at fixed local laws. Simultaneous activation of many leaves makes the limsup **infinite**, still at a fixed exact global exponent and in every fixed congruence class.

Fix any \(\sigma\in(0,2/3]\), and use a [native dyadic Haar cover](irredundant_dyadic_haar_cover_distinct_hit_exponents_to_two_thirds_20261210.md) whose ordered reciprocal degrees satisfy \(w_i=1/e_i\ge\sum_{j>i}w_j\) and \(\sum_i w_i=\sigma\). Choose weights by replacing input \(x_i\) with \(q_i x_i\) for distinct odd primes \(q_i>3\). There is a choice of these primes for which the positive distinct-hit counting function \(N_{r,Q}(X)\) in **each fixed residue class** \(r\bmod Q\) has
\[
N_{r,Q}(X)=X^{\sigma+o(1)},\qquad
\limsup_{X\to\infty}\frac{N_{r,Q}(2X)}{N_{r,Q}(X)}=\infty.
\]
The finite source laws still converge to Haar modulo every fixed modulus.

## Local properties and the global exponent

Odd unit changes leave every dyadic conductor zero unchanged. At an odd prime, at most one term loses its unit coefficient. At each fixed prime-power modulus every other term uniformly contracts each primitive Fourier mode: the inputs 0 and 1 modulo that modulus give distinct phase values with positive probability bounded below by the reciprocal of the modulus. CRT allows this to be checked separately at each prime. Thus the local limit is Haar, uniformly for purposes of eventual finite-prefix coverage at any fixed modulus, regardless of how large the chosen distinct primes are.

The upper bound \(O(X^\sigma)\) for tuples is the same thinned-box bound as before since \(q_i\ge3\). To get the exact distinct exponent in a fixed class choose a finite-support congruence witness, retain its fixed tail, and use the [dominant-slot divisor bound](positive_power_sum_distinct_hits_dominant_slot_bound_20261210.md) on an arbitrarily long fixed head with each variable in its witness residue class. This proves the stated exponent. The argument places no restrictions on the relative magnitudes of the prime weights.

## A batch of binary activations

At stage \(j\), keep the already chosen head fixed (adding finite padding leaves if needed). Choose it long enough that the residue distribution of its independent inputs is within a factor \(1+o(1)\) of Haar modulo every \(Q\le j\), using an error tolerance tending to zero. This is possible uniformly under the unit weighting just described. Choose \(m_j\to\infty\) fresh consecutive leaves and distinct target locations \(\lambda_1,\ldots,\lambda_{m_j}\) in \((1.1,1.2)\). With \(A\) arbitrarily large, choose the new distinct primes so their coefficients \(2^{d_i}q_i^{e_i}\) are as close to \(\lambda_i A\) in relative error as desired. For each slot this only asks for a prime in a fixed positive-relative-width interval centered at \((\lambda_i A/2^{d_i})^{1/e_i}\), provided by the prime number theorem; all orders and windows are fixed before taking \(A\) large.

At \(X=A\) no new leaf contributes; at \(X=2A\) each new variable is binary, and at most one can be nonzero, since every new coefficient is \(>1.1A\). Choose all later coefficients above \(2A\). We get \(m_j\) single-activation layers at \(2A\), each with a translated copy of head values at radius at least \(0.75A\).

For a fixed head with reciprocal sum \(s_h\), its tuple count at radius \(tA\), in an output residue class mod \(Q\), is
\[
A^{s_h}t^{s_h} V_h\,\pi_{h,Q}(r)+o(A^{s_h}),
\]
where \(V_h>0\) is its positive-region volume at radius 1 and \(\pi_{h,Q}\) is the exact uniform-input residue distribution. This is a Riemann sum over each input residue box, valid for fixed head and finitely many \(t,Q,r\) (or uniformly for \(t\) in a compact interval). By the padding choice, translated and untranslated residue classes have asymptotically equal factors \(\pi_{h,Q}\sim1/Q\). Since \(0<s_h\le1\), each new layer therefore contributes a fixed positive fraction of the denominator count at \(A\), uniformly over \(Q\le j\) by choosing \(A\) large enough.

These layers can overlap, but their **off-diagonal collisions are negligible**. Their shifts are distinct, so a collision between representations must have a first differing old slot. For any pair of layer choices and any pair of later old coordinates, the resulting nonzero power difference has divisor-many representations. Each old slot has a strict dominance margin against the other *old* later slots, because the infinite tail is positive. Thus for the fixed head the number of off-diagonal collisions is \(O(m_j^2 A^{s_h-\delta+o(1)})\) for some \(\delta>0\) fixed before choosing \(A\), uniformly in the proposed new coefficient locations. Take \(A\) large enough that this is negligible even compared to the denominator count of each of the finitely many classes. Consequently the \(m_j\) layers add at least a constant times \(m_j\) to the ratio in each fixed class once the stage is large, proving the infinite limsup.

The real anomaly uses batches of simultaneous real-scale thresholds, not a change to a single local conductor. Both local Haar and the exact real logarithmic exponent remain fixed.
