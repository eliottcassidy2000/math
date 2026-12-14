# Dimension zero for every failure of an all-order divisor-phase germ

In the [clipped divisor phase](https://github.com/eliottcassidy2000/math/blob/c0412d70f27acea30cd907ca85f47cfbd98443ab/research/polynomial_divisor_clipped_budget_log_periodic_constant_20261214.md), the set of phases failing the homogeneous all-order expansion has **Hausdorff dimension zero**, although it contains the [dense Gδ set with unbounded second differences](https://github.com/eliottcassidy2000/math/blob/3ebf0e656a0d3c6d79a52836684acf9d5ad53d9b/research/polynomial_divisor_phase_algebraic_flat_germs_and_residual_singularity_20261214.md). In fact the order of available pointwise expansion is governed by the proximity of marked odd cusp-addresses.

Write b=log 2 and \(c_m=-\log m\bmod b\), with odd \(m\ge1\). Let ν be the cusp measure. At a noncusp θ, let F_θ(h) be the two-exponential homogeneous solution with the value and first derivative of the periodic prefactor P at θ. The prior Green formula gives
$$
|P(\theta+h)-F_\theta(h)|\;\ll\; |h|\,\nu(B(\theta,|h|)).
$$
For every fixed B>0, consider the limsup set \(E_B=\limsup_{m\text{ odd}} B(c_m,m^{-B})\). If θ is neither a cusp nor in E_B, then every sufficiently large m satisfies dist(θ,c_m)≥m^(−B). For small h, all the nearby cusps consequently have \(m\ge|h|^{-1/B}\). The superpolynomial address-mass tail in the prior note gives \(\nu(B(\theta,|h|))=O_{\theta,N}(|h|^N)\) for every N. Thus the set of noncusp failures is contained in **every** E_B. A cover using m≥T has total d-dimensional diameter sum \(O(\sum_{m\ge T}m^{-Bd})\), tending to zero if Bd>1. Let B→∞ and add the countable set of cusps. The full failure set has Hausdorff dimension zero.

A second cover measures the strongly singular set more directly. If the symmetric second difference is unbounded below, then along a sequence h→0 the ratio \(\nu(B(\theta,|h|))/|h|\) is unbounded, by the Green estimate. Hence the same argument puts all such phases in the superpolynomial-approximation intersection. No implication in the reverse direction is required: unusually good approximation by address alone still has to beat the actual cusp mass. In particular, a dense Gδ failure set here does not contradict zero dimension, and the dimension claim is for the full failure set, not merely for the specific residual construction.

This statement concerns the marked prefactor. It gives no rate for actual linear-scale divisors.
