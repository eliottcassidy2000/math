# Eventual single-tail monotonicity: one independent peak test, no CRT enumeration

2026-12-24. Closes the finite characterization question of the [three exact rays and eventual coefficient criterion](https://github.com/eliottcassidy2000/each-problem/commit/66785d05f1b7d4ee7eecf72cd1f0277505c68360), using its [exact two-wall tail formula](https://github.com/eliottcassidy2000/each-problem/commit/14d7d4a26c134a6e298f3538057f298bc8800438).

Let C be a nonempty fixed finite set of positive runner speeds, w>max C integer, and mu=M(C)>0. The top peak times t_i and adjacent downward slope magnitudes d_i^-,d_i^+ are rational and positive/integer respectively. Let d_i=min(d_i^-,d_i^+), d_*=min_i d_i, and q_i the reduced denominator of w t_i. The old criterion uses R=lcm_i q_i and the leading loss K_r on every multiplier residue r mod R. All K_r coincide if and only if the actual single-tail optimum M(C union {wj}) is eventually nondecreasing.

**Theorem.** The entire equality test reduces to one inequality per top peak:

    d_i * max(0, mu-floor(q_i/2)/q_i) >= mu*d_*   for every i.

This entails no enumeration of the multiplier residues mod R, and no joint CRT seam.

Proof: when r=0, every time is aligned, so K_0=mu*d_*>0. As a multiplier ranges over its residues mod q_i, its signed phase at peak i covers all q_i grid points, with both signs available for every nonsymmetric distance. If any phase is safe (distance at least mu), the local leading loss is zero. Otherwise the two wall losses are d_i^-(mu+sigma), d_i^+(mu-sigma) in one consistent signed convention. Varying the phase, the least possible loss for this peak is exactly

    min_r K_i(r)=d_i * max(0,mu-floor(q_i/2)/q_i).

For a fixed r the leading loss K_r=min_i K_i(r), so if any peak's least possible loss is below K_0, equality of every K_r fails. The individual peak phase yielding it has a literal multiplier residue modulo q_i; lifting that residue to R is automatic.

Conversely, assume every test holds. A peak i with d_i=d_* must have q_i=1: otherwise its least loss is strictly less than mu*d_*. Such a peak is aligned at every multiplier residue, so K_i(r)=K_0 always. All other peaks have local loss >=K_0 by hypothesis. Their minimum is therefore precisely K_0 on every residue. This proves necessity and sufficiency.

In particular, for mu<=1/3, every q_i>1 contains a safe phase, since floor(q_i/2)/q_i>=1/3. Consequently in this low-margin range the exact eventual monotonicity condition is **full alignment of every top peak**, i.e. every reduced top-peak denominator divides w. This includes the low-margin primitive covering 13-row of the prior counterexample; its finite transient decrease does not contradict the eventual criterion. For mu>1/3 the general per-peak inequality remains exact, including possible unequal slopes.

## Exact finite synthetic replay

For each peak independently choose its q=1,...,8 and slopes 1,...,8. The formula for the minimum of its wall losses can be checked exactly over the q residues for every rational mu in (0,1/2]. For multiple peaks, compute K_0 from the minimum slope, and check the criterion against literal enumeration mod the lcm. The exact integer replay covered 25,088 single-peak charts and 3,000 synthetic multiple-peak banks. The supplied proof does not assume independence of the phases or a density approximation: the minimum over all residues commutes with the minimum over peaks, and the aligned minimum-slope chart supplies a universal upper bound.

Archive lenses: [single-tail barcode](https://github.com/eliottcassidy2000/each-problem/commit/3e4f661115253ba8163227187273a58bb4cc01d4), [minimum shared CRT seam for joint products](https://github.com/eliottcassidy2000/each-problem/commit/79eff6f502260523df5d722df310966c63bbd848), [signed Green kernel](https://github.com/eliottcassidy2000/math/commit/c868d89f4dc70e5be4368eacebce0e188a62cebc), and [sixty plateau](https://github.com/eliottcassidy2000/math/commit/c04df88c36fde5b2a7ff88e013dc152112e09267). A joint product of masks genuinely needs the shared seam; this extremal minimum has an always-aligned witness and commutes with marginal minimization. No unrestricted Lonely Runner Conjecture result follows.
