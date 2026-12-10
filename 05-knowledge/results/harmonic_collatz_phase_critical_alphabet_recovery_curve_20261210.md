# The critical alphabet-limited recovery curve is f times a Gaussian

December 10, 2026. [Euler's alphabet-limited success curve](https://app.slack.com/archives/C0CR5PHT4LR/p1796885413808469) determines the answer above and below the first recovery scale, leaving its critical window open. At budget two, let m=3^(a−2), let k/m→κ>0, and put f=min(1,κ/2). At sample size nearest
    N = 54 m³ (log m + t sqrt(2 log m)),
for fixed real t, the optimum uniform-prior success with k reports per draw tends to
    f Φ(t).
The same limit holds for worst-case starts if shared randomization is permitted. The encoder is nonadaptive: it may vary its per-draw map according to a prescribed schedule or independent shared random seed, but does not depend on earlier observations. The code sees the full endpoint and split and the decoder sees only the k-ary report. This fills the critical-scale gap, not just the first-order threshold.

## Upper bound

Let Q be the spike-free full reference law and apply any prescribed sequence of per-draw encoders to it and to each candidate's experiment. Write Q^N for the resulting product reference and P_x^N for candidate x; the individual factors can vary by draw. Condition on a chosen shared seed when applicable. Denote by D_x the product relative entropy KL(P_x^N || Q^N). Backgrounds of size Θ(m) and bounded spikes ensure a one-draw relative likelihood 1+O(1/m), and coarsening preserves that uniform bound. By data processing and the exact [six-type background table](harmonic_collatz_phase_parity_tv_not_affinity_20261210.md),
    D_x ≤ (N/(54m³))(1+O(1/m))
        = log m + t sqrt(2 log m) + o(1).
Also the average D_x over the m candidates is at most (f+o(1)) log m. For each draw the average relative entropy to the encoded Q equals mutual information plus the divergence of the encoded uniform mixture from encoded Q. Apply the [global alphabet bound](harmonic_collatz_phase_global_alphabet_information_law_20261210.md) to the first term. For the second, before encoding the mixture changes each marked cell by O(1/(mK)) with reference probability Θ(m/K) and has O(m) such cells, where K=binom(12m,2). Its chi-square divergence is O(m^(−4)), also a bound on its KL and on that of its encodings. Summed over N, this term is o(1).

Let l=log m and let α=l−l^(1/4). For each decision event E_x on which the decoder guesses x, the part with log likelihood ratio below α has P_x^N mass at most e^α Q^N(E_x). Averaging over x and summing the disjoint Q^N(E_x) gives total ≤ e^α/m=o(1). Thus average success is bounded above by the average candidate tail probability of exceeding α, plus o(1).

Under P_x^N the sum of log likelihood ratios has mean D_x and variance 2D_x(1+O(1/m)). To see this, expand one-draw log(1+u) for |u|=O(1/m) around the reference law, where E_Q u=0. The mean is half the second moment of u times 1+O(1/m), and the variance is that second moment times 1+O(1/m). The one-draw centered summands are uniformly bounded by O(1/m), so the Lyapunov ratio is O(1/(m sqrt(D_x))) and the normal approximation is uniform when D_x is of order l.

For any fixed large R, candidates with D_x<l−R sqrt(l) have tail probability O(1/R²) by Chebyshev. The other candidates have fraction at most f+o(1) by the averaged entropy bound. Their maximum tail probability is Φ(t)+o(1): their variance is 2l(1+o(1)) uniformly and their mean never exceeds l+t sqrt(2l)+o(1). This proves limsup ≤ f Φ(t) after letting R tend to infinity. All estimates are uniform in the prescribed maps, so averaging over shared randomization is allowed.

## Matching code

Choose a target pool of size min(m,floor((k−1)/2)). Report the candidate plus the sign of its spike for the pool's selected marked cells, and one erasure symbol otherwise. For each selected candidate the two grouped backgrounds are 12m+O(1), and their increments are +4 and −4, by the [candidate-and-sign alphabet](harmonic_collatz_phase_global_alphabet_information_law_20261210.md). The erasure probability is start-independent within the pool. The [Gaussian threshold proof](harmonic_collatz_phase_swap_gaussian_sampling_window_20261210.md) applies to its disjoint candidate scores with null variance N/(27m³)(1+O(1/m)); the null maximum uses log(pool size)=l+O(1), so conditional success tends to Φ(t). The pool has uniform-prior mass f+o(1). For worst-case starts, choose the pool uniformly via shared randomization so every start is included with the same probability and has the same conditional performance.

At the exact critical scale only the fraction f can receive near-full likelihood evidence, and even those starts incur the same Gaussian comparison against the null maximum. This statement concerns a symbolic residue experiment, not actual trajectory sampling.
