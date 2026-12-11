# Rule 30 asymmetric run caps: exact price of partial gate availability

Extend [Shannon's free-gate calculation](shannon_rule30_asymmetric_cap_free_gate_exact_lower_bound_20261211.md). Work in the same disjoint one-/two-pivot model, with caps (1,k), k≥2. The raw pair is conditionally fair even after the gate is disclosed. Let E mean a run of k−1 long bits at a block start. Let H_N count such starts through N completed ticks and F_N count those at which a favorable D=0 pair was actually used. Put z=2^(-(k−2)) and

    L(g) = [4+(2−g)z]/[24−(4+2g)z],        δ(g)=(1/2−L(g))/4,     0≤g≤1.

**Pathwise calibration:** for every fixed causal block policy and fixed g, almost surely

    edits(N) ≥ L(g) N + δ(g)[g H_N−F_N] − o(N).                  (1)

For the policy that takes a pair precisely at E with available gate and otherwise takes a greedy singleton, (1) is equality up to o(N), for every predictable gate process satisfying the fair-proposal assumption. In particular if that policy has a limiting favorable share g among its E-starts, its cost is exactly L(g). If a bound F_N≤g H_N+o(N) holds for every policy, (1) lower-bounds the actual optimum by L(g). This is a shadow-price calibration, not an assertion about the Rule 30 gate frequency on any specific initial right tape.

**Exact comparison model:** if an independent Bernoulli(g) availability bit is exposed before choosing the block length at each new block, the minimal asymptotic cost is exactly L(g), attained by the specified policy. At k=2 this is (6−g)/(20−2g), with g=0,1/2,1 giving 3/10, 11/38, 5/18.

## Proof

Denote the short bit by S and the long-bit run states by L_r. Set λ=L(g), h_S=0, h_1=λ−1/2, h_k=1/2−λ. For 1≤r<k−1 use h_r=h_(r+1)/2−λ. At E choose

    h_E = (1−g)(1/4−3λ/2) + g(1/8−5λ/4).

The two expressions for h_1 are compatible since h_1=z h_E−2λ(1−z); solving gives the claimed fractional-linear formula, also when E=L_1. These h_r increase with r: backward recurrence gives h_r+2λ=2^(-(k−1−r))(h_E+2λ) with h_E+2λ>0, and h_k−h_E>0. The total potential range is 1−2λ<1, and h_1<h_S. Therefore a greedy singleton minimizes cost plus next potential. Its conditional expected increment is λ at all states except E, where its excess above λ is

    A=1/4−3λ/2−h_E = gδ.

A pair with D=0 starting at E minimizes by outputs SL, SL, LS, SL on raw SS, SL, LS, LL. It averages 1/2 edits and final potential 3h_1/4. Its excess above 2λ is

    B=1/8−5λ/4−h_E = −(1−g)δ.

For all other pairs, two successive greedy singleton choices minimize cost plus final potential. Indeed if the raw first choice is illegal it must be edited. If both raw choices are legal, an alternative pays ≥1, more than the entire potential range. Otherwise the second raw bit repeats the first illegally. A strict improvement must pay exactly one edit, move it from the second to the first, and finish with the original first bit beginning a new run (finishing with its other bit has no lower potential than the greedy result). This requires D=0 and a first bit whose first-state potential is lower, namely the long bit, so it starts at E and is the already counted raw LL case. At a pair beginning at E the first greedy singleton cannot leave E as its new state; hence a D=1 pair at E pays excess A, and all pairs starting elsewhere pay nonnegative excess. Summing the conditional inequalities, telescoping h, and using the bounded martingale strong law proves (1). For the specified policy all the inequalities are equalities in conditional expectation.

For independent availability, write the binary draw before the block as G_j. The E-state indicator at that block is determined before G_j. Thus ∑ 1_E(G_j−g)=o(N) almost surely along completed blocks; any policy has F_N≤∑1_E G_j, and the specified policy has equality. This proves optimum in the comparison model, without treating the actual derivative as an independent coin.

## Archive connections

* [Helly clearance-entropy accounting](../../07-reflections/lrc-helly-entropy-accounting-the-three-order-parameters-s598.md): charge the conditional saving, not the marginal number of gate openings.
* [Address-coordinate derivative repair](../../07-reflections/address-coordinate-derivative-repair-s665.md): attach the owner E to a derivative reading before accumulating its gain.
* [Binary LFSR primary clocks](binary_lfsr_tournament_clocks_20261020/BINARY_LFSR_PRIMARY_CLOCKS.md): period and observable phase can separate; the real Rule 30 gate should be read in its aligned phase, not replaced by an independent coin.
