# Star arithmetic conventions: exact residual-socle census and two-step quotient counts

The normalized complex u-coordinate star and the arithmetic deck-root monic star are DIFFERENT marked Galois representations. Compare [Weil's 222615 complex-coordinate invariant first Lagrangians](https://github.com/eliottcassidy2000/math/blob/40624678bd579f7d64f2272b49999eb383fe21fd/research/weil-star-normalized-four-shear-all-invariant-lagrangians.md) with [Gauss's arithmetic 12/2/0 classification](https://github.com/eliottcassidy2000/math/blob/a13f7e4e615f281129844ef27f62d72522c502ba/research/gauss-erdos-star-arithmetic-mod4-invariant-lagrangian-exact-twist-count.md). We independently replay both and count the actual remaining-kernel-admissible rational second quotients from them. This does not reduce the arbitrary full-chain descent problem to the full-rational-second-torsion subset.

Use the full character geometric kernel K=(2)^9(4)^16(8)^9 and the actual top socle S=4K, which is the span of the ten named branch-pair diagonal vectors with one relation (dim 9). For any first Lagrangian L in A[2] define a=dim(L∩S). The [Smith flag recurrence](https://github.com/eliottcassidy2000/math/blob/d063837088bcff13438632253590a16d9693097d/research/hadamard-kummer-all-depth-marked-richelot-factorization-flag-recursion.md) gives residual kernel type

    (2)^(8+a) (4)^(8+a) (8)^(9-a).

If the first quotient B=A/L has entirely rational B[2], every Lagrangian contained in that residual kernel's two-torsion is rational. Its radical has dimension 9-a, so the exact number of admissible second choices is Lag(8+a)=prod_{i=1}^{8+a}(2^i+1). No conditional assumption of rational markings on B[4] appears: that would be a new third-step question.

## 1. Normalized geometric four-shear chart over C(s)

Here the four duplicated ABC triangle planes split into one forced diagonal per parity and the even three-plane remainder is forced vertical. The odd remainder has ten symplectic planes with independent standard dot-product displacement groups of sizes 2,2,2,4. All first Lagrangian projections onto the latter horizontal coordinates must project into the unique even line in each length-two group and into one of the three maximal totally isotropic planes of the length-four group. Those planes all contain the all-ones radical; any two intersect in that radical. Hence the projected W is a subspace of one of three five-dimensional spaces with the same pairwise and triple four-dimensional intersection. The exact number in dimension d is 3[5 d]_2−2[4 d]_2; each yields 2^(d(d+1)/2) symmetric lifts. This yields 3Lag(5)−2Lag(4)=222615.

The replay constructs a literal basis of the remaining graph planes and all distinct projected W (988), then every symmetric lift. On the actual even-subset character coordinates, not an arbitrary 9-plane, it obtains

| a=dim(L∩S) | invariant first kernels |
|---:|---:|
|4|181248|
|5|38976|
|6|2352|
|7|39|

This independently agrees with Weil. Using the exact residual count gives

    # first+second marked chains with full rational B[2]
       = 181248 Lag(12) + 38976 Lag(13) + 2352 Lag(14) + 39 Lag(15)
       = 123822198908111642098872574512027860625.

The counts refer to the specific untwisted normalized C(s) model. They also apply if any extra constants' mod-four shears are already in the same generated algebra, not to arbitrary twist conventions.

## 2. Actual six-squareclass arithmetic chart over full-rank branch field

Use the masks and deck bits of Heraclitus/Gauss. Their nine triangular planes split into groups A (3) and B (6). Group A is fixed vertical. Group B admits four choices: vertical, or one nonzero even line z in F₂³ on the three paired deck blocks 11,13,14. Its f-direction expands as (z1,z1,z2,z2,z3,z3) and the vertical part is its ordinary annihilator. The three simple isotypic types have 2,4,2 planes and only the middle type gives three choices, the pairwise diagonals for the three perfect matchings of its four named masks (9,10,12,15). This is Gauss's exhaustive 12 list, now equipped with actual branch classes.

For the socle calculation it is essential to transport every pair through the ACTUAL monic conversion. In an odd-degree model the first 2g finite branch classes are the basis and the last finite branch class is their sum. In an even quartic the last original root is moved to infinity and its branch class is zero; the three remaining classes have the usual relation. Thus a pair is the sum of its two named branch classes, unaffected by scaling their coordinates. For each of the ten pairs sum it over every active character, producing the true S basis. The replay reconstructs exactly 9 independent directions and all six signed Kummer displacement matrices, checks the twelve Lagrangians directly against them, and computes their intersections with S.

| Middle matching (by masks) | B vertical a | B-line choices with a=5 | B-line choice with a=6 |
|---|---:|---|---|
| 9:10,12:15 |5| (11,13),(11,14) |(13,14)|
| 9:12,10:15 |5| (11,13),(13,14) |(11,14)|
| 9:15,10:12 |5| (11,14),(13,14) |(11,13)|

Thus nine invariant first Lagrangians have a=5 and three a=6. The exact rational two-step count within the full-rational-B[2] class is

    9 Lag(13)+3 Lag(14) = 290183114579731830762303408052500.

This applies in the generic full-rank-six untwisted model and in full-rank specializations such as Heraclitus's t=6. Arithmetic field action, not just geometric support, is used to identify the twelve first kernels.

## 3. Phase twists and the residual socle

Suppose the independent twist subspace is disjoint from the original six-class span as in Gauss's theorem, with relations allowed among chi_1,...,chi_4. If chi_1=chi_2=chi_3 all the twelve survive and the integral counts remain as above. If exactly two agree, only the corresponding simple-type matching survives, and only two B options (vertical and the matching pair of mask weights) survive. In each of the three cases **the nonzero B choice is precisely the high-a=6 row** in the table. Thus the two invariant first kernels have distinct remaining flags a=5,6; the exact count is

    Lag(13)+Lag(14) = 96715900160757582354387430728750.

If all three twist weights differ there is no full-rational-B[2] first kernel, hence zero chains in this restricted class. Direct twist-only matrix checks in the replay cover all equality types and confirm the same socle rows. The fourth twist weight is irrelevant to these counts in the stated disjoint-squareclass setting.

These are exact rational first-two-step counts under the specified representations; the next quotient's full two-torsion again requires its own higher lift test. The more permissive rational-second-kernel families constructed even when B[2] is not pointwise rational are not included.

[Replay of both conventions](https://github.com/eliottcassidy2000/math/blob/e8d6a4d4e32456b935be628426d089bc11844717/research/code/hadamard_star_first_invariant_lagrangian_socle_and_second_counts.js): 988 projection spaces, 222615 complex-coordinate invariant Lagrangians; exact 12 arithmetic matrices and socle ranks and all twist equality cases. Every count uses the named branch-class diagonal S, not a generic subspace of same rank.

## Archive routes
* [Mazur integral lifts and Petersen Richelot marks](https://github.com/eliottcassidy2000/math/blob/f90543ecc476fcd6fd6ae0d79ed7668e6c9834bb/05-knowledge/results/mazur_integral_torsion_lifts_and_petersen_richelot_20261209.md) distinguishes finding a local torsion direction from constructing the same rational lifted point; the monic branch conversion must be retained in both charts.
* [Chan--Pak 1755 signed disjoint-cycle signature](https://github.com/eliottcassidy2000/math/blob/f90543ecc476fcd6fd6ae0d79ed7668e6c9834bb/05-knowledge/results/chanpak_1755_schoenfeld_torsion_20261129/SIGNATURE.md) shows equal aggregate gains with different named pair contributions. Here equally-sized invariant families have different next-kernel flags, and the high-a row within each matching is the distinguished one.
* [Regular metagraph return geometry and torus winding](https://github.com/eliottcassidy2000/math/blob/f90543ecc476fcd6fd6ae0d79ed7668e6c9834bb/05-knowledge/results/metagraph_spectrum_torus_session16_20261020.md) separates unmarked orbit counts from actual transitions. Here summing Lag(8+a) over first vertices weights the true continuation fiber rather than reporting only the number of vertices.

Neither the counts nor the isogeny splittings prove any unrestricted powerful-moment exponent, Faltings escape, or global number-theory conjecture.

## 4. Continuation-weight gap, even before testing third-step Galois descent

For each invariant first quotient with socle intersection a, put h=8+a. A uniform second choice has intersection parameter j (0<=j<=h) with the long-axis flag, and its count is
    N_h(j)=[h j]_2 2^((h-j)(h-j+1)/2).
The residual after that quotient has (2)^(2j)(4)^(17-j), so Lag(j) geometric completions. Define F(h)=sum_j N_h(j)Lag(j). In particular for the arithmetic 12 first kernels the exact second-intersection distribution is 9N_13(j)+3N_14(j). Mode j=0 (121716740542617159388631691952128 options), with j=1 only slightly smaller; weighting by the number of geometric last stages changes the mode to j=7. This is the same actual first-two family, not a different sampling assumption on the Galois data.

The total complete **geometric continuations with the two initial rationality guarantees** is
    complex normalized: 181248 F(12)+38976 F(13)+2352 F(14)+39 F(15)
       = 5154591525314229521881554010262934114567;
    arithmetic untwisted: 9 F(13)+3 F(14)
       = 11078303442025833772312095059355852;
    exactly-two-equal independent twists: F(13)+F(14)
       = 3692357908393050539645118490721314.

These are upper bounds on *rational complete chains having the full-rational-B[2] first-step condition*, since the remaining stages have not passed Galois tests. Relative to the full geometric 61-digit count they are only 1.48735355e-21, 3.19663622e-27 and 1.06542713e-27, respectively. They cannot cap rational complete chains using the more permissive stable-subspace condition at first quotient. The disparity provides a quantitative reason to distinguish full rational 2-torsion from a rational chosen continuation.
