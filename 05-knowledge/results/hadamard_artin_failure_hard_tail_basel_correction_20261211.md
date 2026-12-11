# Second-order hard Kummer tails and an overshoot scale

Under the hypotheses in [the hard-conditioned logistic proof](https://github.com/eliottcassidy2000/math/commit/a30fed13f69d756442e656f1ff1a417531ac7921), keep the exact cutoff u=S_α(z), n_z=z/log²z, and put Δ_η=η z^(1−α)/log²z for fixed real η. Then on the original arithmetic prime ensemble,

    log Pr(B≥u+Δ_η) =
       sum_(3≤q≤z) log(1/[q(q−1)])
       + [π²/(12α)−2η+o(1)] n_z.

In particular the second-order correction in the canonical moment **does** survive in the hard-tail probability. For each fixed η>0 the conditional log overshoot probability, given B≥u, is −(2η+o(1))n_z; thus the overshoot is o_P(z^(1−α)/log²z).

Proof: at t_0=2z^α, the [arithmetic moment expansion](https://github.com/eliottcassidy2000/math/commit/a46351660da986ae2fb88983ae240b3548aa2686) gives the upper bound by Chernoff. For the lower bound choose the centered t_+ with model mean u+Δ_η+δ, δ=z^(1−α)/log³z. Since Δ_η+δ=o(z^(1−α)/log z), the hard-conditioned proof still gives t_+−t_0=o(z^α/log z), and the tilted arithmetic mass in [u+Δ_η,u+Δ_η+2δ] tends to one. Let T=u+Δ_η. Throughout the interval between t_0 and t_+, K'(t)−T=o(z^(1−α)/log z) (by monotonicity and the mean estimates at the two endpoints). Thus K(t_+)−t_+T differs from K(t_0)−t_0T by o(n_z). Lose at most 2t_+δ=o(n_z) while untilting the window and then use the relative arithmetic moment comparison. This proves the stated expansion. Its subtraction at η=0 gives the conditional assertion.

Do not replace the finite sum of log Kummer densities by its leading approximation −2z when using this formula: the exact sum is what supplies the arithmetic baseline at the finer resolution.
