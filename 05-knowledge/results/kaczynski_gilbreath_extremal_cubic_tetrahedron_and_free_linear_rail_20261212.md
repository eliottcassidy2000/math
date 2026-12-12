# A tetrahedron is the exact quadratic fiber over a saturated invisible cubic

2026-12-12. Refines [Euler's sharp top-degree ℓ¹ budget](https://app.slack.com/archives/C0CR5PHT4LR/p1797062893837079) and [the independent arity programming](kaczynski_gilbreath_invisible_banks_higher_interaction_programming_20261212.md). All coefficients are for relative singular-series log weights; actual primality is not asserted.

Use a fixed admissible invisible bank, r common far sites, and neutralize all primes <=P by having every far site match a common occupied residue. Take P above the bank diameter and total number of sites, and express the Boolean coefficients in signs z_i∈{−1,1}.

**Exact nonlinear closure and free linear rail.** At each prime p>P let K_p be the finite set of its possible coefficient vectors of degrees 2 through r (over all residue placements of the far sites). The closure of attainable nonlinear vectors is precisely the compact sum

    { sum_(p>P) v_p : v_p∈K_p }.

All these sums converge absolutely, as the local degree-q coefficients are O(p^(−q)). CRT realizes any finite choice and the unconstrained higher-degree tail is uniformly small, proving both directions. Its convex hull has support function sum_p max_(v∈K_p) <u,v>, without assuming the sum itself is convex. Independently, its entire linear fiber is R^k: once a finite initial bank is programmed, at arbitrarily large distinct primes match only one optional site and send all other far sites to a common fixed site. The resulting knob changes only the linear coefficient of that bit, with either sign and magnitude Θ(1/p). A finite correction approximates any targeted linear tilt using the divergent sum of 1/p on each periodic stream. The small uncontrolled tail after the final CRT cutoff is handled as in the pair theorem. Thus one can tune linear terms on the boundary of the nonlinear closure, not just near zero. For r=2 this identifies the entire joint closure as the top-degree ℓ¹ ball times R^k.

**Exact fiber for r=3.** Fix a triple A={i,j,k}. Let L_p(h)=log(p−m−3+h), where m is the fixed branch size, and put

    C_p = Δ³L_p(0)/8 > 0,
    B_p = −[Δ²L_p(0)+Δ²L_p(1)]/8 > 0.

Let S=sum_(p>P) C_p and B=sum_(p>P) B_p. At the extremal cubic coefficient +S on z_i z_j z_k, the three quadratic coefficients in that triple have *exactly* the following fiber in closure:

    −B · conv{(1,1,1), (1,−1,−1), (−1,1,−1), (−1,−1,1)}.

All other nonlinear coefficients are zero, and every linear coefficient is free. The same quadratic tetrahedron lies over the extremal cubic −S.

Proof: attaining the extremal cubic requires every prime to contribute its maximum C_p to that very triple—each prime has independent per-prime bound C_p and their sum is S. Thus at each p the three new residues hit three distinct optional marks of i,j,k. If their labels are signs σ_i,σ_j,σ_k, the occupancy discount is h=(3+σ_i z_i+σ_j z_j+σ_k z_k)/2. The cubic Fourier coefficient is C_p σ_iσ_jσ_k; the three quadratic ones are −B_p times the pairwise products of the three signs. The extremal sign fixes their triple product, but for either fixed triple product their pair products range over the same four vectors with even sign. A given prime thus contributes its B_p to one of four tetrahedral corners and supplies no other nonlinear coefficients.

For all sufficiently large P, every B_p is at most one third of its remaining tail, since B_p~1/(4p²). Therefore any division of B into four nonnegative budgets can be realized by assigning these sorted weights to the four corners. Indeed with residual total B_p+tail the largest budget is at least its quarter, hence at least B_p; assign B_p there and iterate. Each residual tends to zero. Conversely every assignment is such a division. CRT and closure then give exactly the claimed tetrahedron. In particular even a maximal pure cubic, with *zero* quadratic and arbitrary linear terms, is feasible in closure.

The tetrahedron is the compatibility constraint that independent pairwise tuning cannot see at saturated cubic budget.
