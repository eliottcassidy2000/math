# Every fixed phase budget has the same adaptive alphabet scale

December 10, 2026. The [budget-two sieve](collatz_phase_adaptive_sublinear_alphabet_sieve_20261210.md) and [prefix converse](harmonic_collatz_phase_adaptive_gaussian_alphabet_converse_20261210.md) give a critical alphabet scale m/sqrt(log m). [Shannon's arbitrary-budget one-switch analysis](collatz_general_budget_global_alphabet_success_and_sublinear_adaptation_20261210.md) gives the Gaussian window with a somewhat larger alphabet. Combining the typed singleton-spike channel with the sieve and the converse gives the same sharp alphabet scale at **every fixed budget b≥2**. Constants below can depend on b; depth grows with b fixed.

Let m=3^(a−b), let C_b(L) be the leading full one-observation capacity in [the weighted-square formula](collatz_higher_budget_capacity_and_binary_threshold_not_sign_20261210.md), and write N C_b(L)=log m+t sqrt(2 log m). Use transcript-adaptive reports with alphabet k and no encoder-private raw history. Then:
* If k≫m/sqrt(log m), optimal success tends to Φ(t), even worst-case.
* If k≪m/sqrt(log m), optimal uniform-average success tends to zero.

In the regime k at least a sufficiently large constant depending on b, optimal fixed-error cost is of order
    [log m + m/k]/C_b(L),
with k capped at m for the order estimate. The comparable-constant Gaussian boundary is not evaluated by these bounds. [Euler's boundary law](https://app.slack.com/archives/C0CR5PHT4LR/p1796885609695839) for b=2 addresses the smaller alphabet m/log m and the first-order time scale.

## Sieve with a fixed number of marked types

For a given candidate x, there are d_b=O_b(1) nonzero marked types, where a type is a word and split. They are disjoint from all other candidates' marked cells, and their increments sum to zero, in fact separately for each word. Their backgrounds are Θ_b(L^(b−1)), normalizer Θ_b(L^b), and increments O_b(1). For as many as h=floor((k−1)/d_b) candidates, give each marked cell its own symbol and send everything else to erasure. This erasure is start-independent: either all of the true candidate's perturbed types are reported, or their signed sum lands together in erasure. If x is active, its likelihood relative to the null is changed only at its own marked cells. If another start is planted, the likelihood score for x has exponential mean one under that start, since x's cells are unchanged and their complement has the same total mass.

The one-observation KL for an active planted candidate is C_b(L)(1+O_b(1/L)); its score variance is 2C_b(L)(1+O_b(1/L)), and its increments are bounded by O_b(L^(1−b)). These follow by Taylor expansion of the normalized spike ratios and the common capacity coefficient. Hence the half-sieve works with R_j=ceil(B_b(u+j+1)/C_b(L)) observations per group at stage j, for a large fixed B_b. Under the true label, Bernstein bounds falling below half its expected score by O_b(exp(−2(u+j+1))); under another label, the exponential-mean bound plus Markov controls the number of false contenders crossing that threshold, exactly as in the budget-two sieve. Conditionally on previous survival the data are fresh. The total screening error is O_b(exp(−u)) and the screening cost O_b((m/h)(u+1)/C_b(L)), by geometric halving. If h≥m no screening is necessary.

Above the alphabet scale let u grow slowly enough that screening costs o(sqrt(log m)/C_b(L)). Report all surviving candidates thereafter. Their scores satisfy the full Gaussian comparison: the planted score has normal fluctuations on the sqrt(2 log m) scale, and a union bound on null exponential scores gives the same success lower bound at threshold log m+ω(1), with ω(1)=o(sqrt(log m)). The full raw experiment supplies the matching upper bound via the [fixed-budget Gaussian theorem](harmonic_collatz_phase_tv_bit_capacity_large_budget_20261210.md). Taking u a sufficiently large constant and allowing O_b(log m/C_b(L)) final observations instead gives the stated fixed-error order upper bound.

## Reverse-KL prefix bound at any fixed budget

For a prescribed k-report map with a given history, each bin has background B and perturbations D_x summed over typed cells targeting x. The same sign-restricted Cauchy–Schwarz argument as in the [global alphabet bound](harmonic_collatz_phase_global_alphabet_information_law_20261210.md) gives
    sum_x D_x²/B = O_b(L^(1−b)).
Indeed the energy of the entire collection of one candidate's marked cells is O_b(L^(1−b)); all weighted background portions contributing to the sum over candidates have total ≤B. Relative likelihood errors are O_b(L^(1−b)). Taylor expansion of reverse KL, normalization by Θ_b(L^b), and division by m show that the mean over candidates of the one-step divergence to the planted law is O_b((k/m) C_b(L)). This remains true after arbitrary randomized nonnegative pooling.

Under the common reference law the transcript history is independent of the candidate. Thus the reverse chain rule and Pinsker give distance O_b(sqrt(H (k/m) C_b(L))) between actual prefix transcripts of length H and reference prefixes, averaged over candidates. Replacing any such prefix and giving the decoder all remaining observations bounds success by
    S_full(N−H)+O_b(sqrt(H (k/m) C_b(L))).
Below the alphabet scale choose H with sqrt(log m)≪H C_b(L)≪m/k and H≤N. The error tends to zero while the remaining full sample count is below the Gaussian window by an unbounded number of widths, proving the converse. Taking H=N also proves the fixed-error lower order m/[k C_b(L)]; the uncompressed threshold gives the log m part.

The change from budget two to arbitrary fixed b changes the time unit and the constant-size report attached to a candidate, not the alphabet scale. The decisive feature is the zero sum of a candidate's marked corrections, so that deleting all its types is exact, rather than a small-error approximation. This is a symbolic residue experiment.
