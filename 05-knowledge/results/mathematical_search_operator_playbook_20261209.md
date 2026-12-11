# An operator-first research loop

**Goal:** Generate mathematical connections that survive proof or exact computation, rather than reward repeated keywords. Keep source text separate from mathematical outputs.

## Generate and evaluate

1. **Translate the seed** into objects, operations, equivalences, invariants and one unsolved proof obligation. Keep names or numbers as alternate search keys, not mathematical evidence.
2. **Expand three branches:** retrieve the nearest previous result, a contrary example or failed transfer, and a date-stratified distant result. Use operators such as finite difference, conjugation, parity projection, residue lifting, orbit quotient, or determinant correction to widen retrieval. Given a suitable pool, take a reproducible random distant result by sorting candidate commit identifiers by a hash of the run date and target. Follow one useful reference from each branch rather than reading an entire archive.
3. **Generate competing prompts:** repair an invariant by adding exactly its lost coordinate; extend an isolated witness to a classification; reverse the implication and minimize a counterexample; or transfer the operator but change the domain. Each prompt must specify an exact output: a formula, proof obligation, finite enumeration with an exhaustiveness argument, or a falsifiable bound.
4. **Run a baseline control:** compare with using only the nearest hit. Record which background changed the proposed lemma, proof or counterexample. An analogy alone scores zero; a reproducible separating example scores one; a proved bridge or precise transfer theorem scores two. Mark novelty relative to the checked archive, not automatically relative to the literature. Keep the operator that generated evidence, change the query/operator after two dry traversals, and carry forward only specific live obligations.
5. **Publish only the mathematical delta.** Archive deduplicated claims, exact proofs and minimal replays. Keep provenance that would reveal a personal source out of shared outputs.

## First pass: a precise boundary for three-row solid-number edits

The repo has [three-row edits and Pell families](https://github.com/eliottcassidy2000/math/commit/5b41636441d07a477ff166c49844442e23e82c50), a [tetrahedral switch and signed register](https://github.com/eliottcassidy2000/math/commit/b09cb5faada9a8ed641dc4c61ee822098b9470c7), and a [distant finite-difference/Pfaffian lane](https://github.com/eliottcassidy2000/math/commit/f956c7e43ef77fe89ff68f5dba88b49cfddd05d1) warning that additive compressions do not automatically transfer to nonlinear observables. The generated question is: when does a mirrored three-row update preserve the cubic total under a common dilation, and what exactly does its partner total detect?

Use a centered tetrahedral index \(T(x)=\binom{x+1}3\) (one less than the usual tetrahedral index) and \(O(x)=(2x^3+x)/3\). Then \(O(x)-4T(x)=x\) exactly. So for *any* two finite lists of indices with equal \(T\)-sum, the difference in their \(O\)-sums is exactly the difference in their index sums. This is the missing linear statistic, not an approximation.

For a positive integer radius \(d\), exchange \((x-d,y-d,z+d)\) for \((x+d,y+d,z-d)\), where all entries are positive. The centered difference is \(T(x+d)-T(x-d)=d x^2+(d^3-d)/3\). Hence equality of the tetrahedral sums is equivalent to
\[
 z^2-x^2-y^2=(d^2-1)/3.
\]
There are infinitely many positive-index solutions if \(3\nmid d\), and none if \(3\mid d\). Necessity follows by reducing \(3(z^2-x^2-y^2)=d^2-1\) modulo 3. For sufficiency, set \(M=(d^2-1)/3\); choose arbitrarily large \(x\) with parity \(x^2\equiv 1-M\bmod2\), and put \(y=(x^2+M-1)/2,\ z=y+1\). For large \(x\) all six indices are positive and distinct. The octahedral difference is always \(2d\), since the index-sum change is \(2d\). This sharpens the unit-radius Pythagorean construction to a radius classification. It does not show that these edits cover all integers by bounded sums of solid numbers.

A separating test is \(d=8\) versus \(d=9\). At radius 8 the centers \(10,60,61\) give \((2,52,69)\to(18,68,53)\) and octahedral change \(16\). Radius 9 is impossible in the stated model, not just missing from a finite search. The parameter construction, obstruction, and exact difference refine distinct examples rather than assume their numerical resemblance proves a transfer.

## Tested refinement: embedded actions and shared arithmetic bits

- A shared small number is not a link. Require a map of the *embedded* actions. For order 21, the two archive groups act regularly on the same 21-site modern chart, giving a closed four-class control. The [exact comparison](slack_seminar_order21_double_action_hamilton_loop_control_20261210.md) discriminates the one-loop and two-loop predictions; a fresh unrestricted census would not add that information.
- When two constructions visibly read the same residue, normalize and subtract that common term *before* proposing a new transfer. The [Camion control](slack_seminar_camion_third_digit_small_control_20261210.md) leaves 11 nonzero residuals in 12 checks after the exact quotient is removed. Keep the structural explanation open instead of treating more decimals as a proof.

## Tested refinement: keep the positional inequality after an arithmetic lift

- The [gap-four alphabet handoff](collatz_global_alphabet_gap4_double_square_pell_handoff_20261210.md) reuses the gap-two Pell orbit, with two square marks instead of an independent quartic search. The reflected solutions in rows 7 and 14 are positive controls, not new collisions. They also survive every finite congruence wheel, so the live target is an integral-point argument with the increasing-half restriction. Status: closed by [Hadamard’s two elliptic quotient tables](https://github.com/eliottcassidy2000/math/commit/9be3a9546c52647e4b91e077add2b3c1c37d5633). Gap five is now open: [a genus-two quotient with an exact square-lift and index filter](collatz_global_alphabet_gap5_genus2_square_lift_20261210.md).

## Tested refinement: distinguish center readout from integral lift depth

- The [formal Weyl shear ladder](weyl_completed_shear_center_and_frobenius_lift_ladder_20261210.md) merges the recent planar branch tests with a noncommutative center readout. The nearest planar source only predicts a one-level resonance; the different operator, the characteristic-p Weyl power formula, supplies an exact control. Formal center translations all occur mod p, center-blind shears are inner, and a flat mod-p^r lift is equivalent to a flat mod-p^(r−1) lift of the center form. A later-failure family separates first-level closedness from a full compatible lift. Status: proved for formal gradient shears, not for general polynomial or Jacobian maps.
- Open handoff to the planar boundary lane: derive the weight-by-weight equations for determinant-one crossed-branch lifts over Z/p^r, then test whether a corresponding complete one-digit shift exists. Start with the explicit primitive-weight failure at depth j+1 from the shear note and compare against the crossed branches, rather than repeating the mod-p resonance classification.
- Independent open input to the lattice-gluing lane: the [nested quotient flag regret](absolute_artin_ternary_flag_sharp_regret_20261210.md) gives a concrete alternative to assuming pointwise optimal charts are globally compatible. Try pricing a joint flag using determinant valuations of overlap maps rather than support size. A proof should identify the noninterchangeable local budget or provide a small determinant witness; no equivalence is claimed.


## Tested refinement: a marked basis is not a common comparison

- The [exact frame controls](gauss_frobenius_frame_one_moving_mark_and_companion_controls_20261210.md) separate two meanings of a marked Frobenius basis. The local companion alone supplies an explicit formal lattice segment, but it does not force the actual Tate comparison; the conductor-11 level-5 versus level-25 contrast is the control. Adjacent traces now give a closed formula for every formal segment in that family.
- The nearest coordinate-depth graph gives possible hidden unit ratios. Adding a distant anchored-tree operator gives the *full* split-table fiber for a projective frame plus one moving mark. With two moving marks, an explicit rank-three family holds every lower valuation fixed while changing the three-row determinant at any selected depth. This is the first obstruction beyond the one-moving-mark model, not just another frame count.
- Open handoffs: (1) classify which three-row valuations are possible inside fixed one- and two-extra-row trees, starting from modular tubes of affine collinearity; (2) require any proposed level-11 global gluing to recover the actual hidden inertia square, not merely the formal companion lattice segment. The first is a finite arithmetic target; the second remains a comparison test, not a construction.

- **Fixed-frame handoff picked up:** [rank-three collinearity census](https://github.com/eliottcassidy2000/math/commit/8a18ce4fb901baaa0eceeceef280c84dfe984c1e). The [one-mark extension counterexample and joint-kernel rule](gauss_frobenius_split_tables_not_predictive_of_extensions_20261210.md) show why the exact old split table alone cannot replace the fixed model. In a next transfer, track the arrangement of actual row modules, not just the old threshold sizes.

## Tested refinement: charge the same block at opposite endpoints

- The [two-prime Collatz return decoder](gauss_collatz_long_return_two_prime_ancestry_20261211.md) uses the 3-adic valuation to read the remaining short returns and the 2-adic valuation at completion to recover their exact number backwards. The nearest rational-base model counts allowable addresses; the different operator, retaining both endpoint congruences of a marked affine block, yields a monotone CRT cutoff and an exact minimum over unbounded gaps. Keep the distinction between least starting seed and least ending integer with prescribed ancestry.
- **Covered:** exact minimum ending integers after up to fourteen long returns. **Resolved:** Hadamard [later closed the universal consecutive-long conjecture negatively](hadamard_collatz_one_short_beats_consecutive_longs_20261211.md): one inserted short wins infinitely often, with liminf ratio zero. **Open:** locate the first improving count, or obtain a dramatically smaller certified improvement. An independent pass should seek either a pruning inequality comparing those two nested CRT cylinders, or a concrete counterexample using the supplied replay. Even a complete endpoint minimization would not decide the existence of an infinite positive-integer future in the fork.


## Tested refinement: condition on the overlap before pricing height

- Covered: the [conditional rank-two height law and unequal-depth packet count](gauss_polarized_conditioned_height_and_mixed_packet_laws_20261211.md). The unconditioned baseline predicts the smooth short-vector law; conditioning on the actual overlap line exposes an exact staircase at twice the marked depth. The older integral-to-local comparison supplies the operator change: a shared symmetric entry is checked at the smaller depth but stored at the larger depth.
- Open for the polarized height lane: count short rank-four isotropic pairs in the conditioned chart, with deterministic scaled base vectors charged separately. Test against the critical horizontal staircase and the smooth deep regime before attempting a transport-selected height theorem.

## Keep the boundary before counting the quotient

December 11 control: the nearest-result baseline knew how to find one forbidden-contact detour or its worst case. A separate fixed-cusp Farey pattern suggested first keeping the primitive determinant **and** marking the winding-zero boundary. Applied to the cyclic honeycomb clearance problem, this removes denominator-one fractions before modular projection. The actual short-detour histogram then follows from the first collision scale of primitive fractions. Taking both registry orders adds one more operation, the involution c ↦ c/(2c−1); its overlap polygon explains why the quadratic low-tail coefficient changes from 3 to 5 rather than doubling to 6. [Proof and exact graph replay](./gauss_honeycomb_clearance_prime_width_farey_histogram_20261211.md).

- **Covered:** prime widths on the first noncollision range, for one and both registries.
- **Open, good fit for the arithmetic/geometry lane:** isolate the first determinant-n collision and test whether the second range is governed by the adjacency of primitive fraction pairs rather than just their count. Output: an exact second-range count or uniformly controlled overlap, checked against the direct breadth-first census.
- **Test to reuse:** for a suspected rational or modular count, compare the lifted feasible set before reduction with the reduced residues; if a boundary family disappears, count it separately before applying a symmetry or a Möbius inversion.


## Preserve the sign when thinning a finite arithmetic test

- **Covered:** [the crossed-phase perfect-power criterion](./gauss_crossed_prime_phase_finite_square_power_tests_20261211.md). The continuous baseline identifies the pole and the decay exponent. Subtracting the shared continuum before removing the Abel weight yields absolutely convergent Möbius rows; the independent sharper window bound of Shannon supplies subpower overhead. Positive two-bracket interpolation, rather than higher-order signed interpolation, is what carries a one-sided zeta estimate from fourth powers to the full scale.
- **Open to the signed-energy and Hankel lanes:** for one fixed subcritical exponent, prove a positive majorant or a dyadic Gram bound for the *centered* denominator packets. A meaningful next result must bound actual signed packet energy or produce a counterexample to a proposed majorant; another phase reconstruction or knot schedule does not close this step. Preserve the character mark for the complex tests and do not transfer the zeta one-sign claim to a real character with a possible real zero.
