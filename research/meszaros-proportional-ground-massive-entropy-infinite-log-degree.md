# Degree-proportional killing gives an extended-real massive entropy identity

[Heraclitus's logarithmic-degree audit](https://github.com/eliottcassidy2000/math/blob/16c3d2e88e2205bb95059ba450b6714843708f7d/research/heraclitus-meszaros-question74-log-degree-extension-grounded-finite-trace-projection.md) and [Neményi's massive interpolation](https://github.com/eliottcassidy2000/math/blob/c430e59241b227b14a7a3f4f1174f15dbfd66a34/research/nemenyi-meszaros-question74-unimodular-tree-entropy-random-past-massive-interpolation.md) identify WUSF random-past entropy at finite expected log degree. Here the **massive** identity works even at infinite expected log degree if cemetery conductance is proportional to the degree. Massive random-past entropy is then infinite at every positive mass. This does not exchange that infinity with the zero-mass limit and does not yet settle [Question 7.4](https://arxiv.org/pdf/1905.11459#page=27) in the infinite-log case.

Let G be an infinite connected locally finite simple unimodular graph, D its diagonal degrees, and N=D^(-1/2)L D^(-1/2). Set z>0. Wilson's method with cemetery edge z deg(v) kills at each step with fixed probability z/(1+z); its finite tree components follow by the unit-to-root mass transport. Its ordinary edge kernel is K=B_tilde^*(N+zI)^(-1)B_tilde with b_tilde_e=D^(-1/2)(e_u−e_v). Let C(o) be the massive component, rho_z(x)=Pr(x is a root | G), and π_C(v)=deg(v)/Σ_C deg. Conditional on the ordinary forest the ground-root law on each finite component is π_C (the weight of the root choice is proportional to its actual cemetery conductance). Write rho=E rho_z(o).

Then in extended-real form
    h_random-past(F_z)
      = τ log(N+zI) − rho log z
        + E[(1−rho_z(o)) log deg(o)]
        − E[H(π_(C(o)))/|C(o)|].
Only the positive log-degree term can be infinite. In particular 1−rho_z(x)=(N(N+zI)^(-1))_(x,x)≥1/(2+z), since 0≤N≤2I and N_(x,x)=1. Thus if E log deg(o)=∞ every one of these proportionally grounded forests has infinite random-past entropy.

## Why the Russo calculation remains integrable

Use Neményi's same reveal weights T,0,1 on selected/absent/unrevealed edges, but use the normalized incidence b_tilde. The resulting operators lie between zI and (z+2T)I. Changing one reveal bit changes the operator by δ b_tilde b_tilde*. For a fixed polynomial in the operator, the **sum of absolute diagonal changes** is bounded by the trace norm using the power telescoping; it costs only C_p |δ| ||b_tilde||². Unimodularity with q_e=||b_tilde_e||²=1/deg(u)+1/deg(v) gives E Σ_(e incident o) q_e=2, even if expected degree is infinite. This justifies signed MTP and the integrated Russo formula by local polynomial toggles. As in the bounded-degree proof, approximate log and its derivative together on [z,z+2T].

For the positive-sampling conditional prob g_T, the variational argument for infinitely many marks is unchanged: both operator bounds are global, and the normalized column norm is ≤sqrt(2). It gives g_T↓g, the real conditional probability after the infinite reveal. The absent logarithm −log(1−g_T) is bounded by a z-dependent multiple of q_e, since g_T≤min(q_e/z,2/(2+z)). On the present part subtract the selected edge contribution log T before taking T→∞. Its negative grows monotonically to −log g on edges belonging to the sample; after averaging over that indicator it is interpreted as −g log g, possibly with infinite sum. Thus there is no unjustified dominated convergence in the present part. The expected selected-edge density is 1−rho and finite.

## Terminal forest

For a finite tree C, the positive eigenvalue product of D_C^(-1/2)L_C D_C^(-1/2) is (Σ_C d_v)/∏_C d_v, with d_v the original degrees. Each cofactor is 1/∏_{u≠v}d_u by the tree determinant, and the sum of cofactors is the pseudodeterminant. Therefore the terminal normalized trace, after subtracting (1−rho)log T, decreases to
    rho log z + E[ (log Σ_C d_v − Σ_C log d_v)/|C| ].
It is bounded above at T=1, so monotone convergence applies, also when the limit is −∞. The representation log Σ_C d_v=H(π_C)+Σ_C π_C(v)log d_v must not be split into two infinite expectation terms: write the difference on each finite component as H(π_C)−Σ_C(1−π_C(v))log d_v, then use MTP for the nonnegative sum. This gives the formula and divergence claim without an ∞−∞ subtraction.

Zero-mass conditional probabilities converge locally by the same finite-trace grounded projection calculus, using columns normalized on the vertex side. That convergence alone does not control the entropy mass escaping to high-degree vertices. Thus the current result does not infer that the WUSF random-past entropy is infinite at infinite expected log degree.

## Archive bridges
- [Odd-link one-port counting](https://github.com/eliottcassidy2000/math/blob/aefe90fffda1aa6f3b117bd5b30e9eeb93e865d7/research/erdos600_odd_link_blowup_one_port_entropy_20261213.md) counts the active port, not the full incidence volume.
- [Honeycomb cyclic skew tree tails](https://github.com/eliottcassidy2000/math/blob/aefe90fffda1aa6f3b117bd5b30e9eeb93e865d7/05-knowledge/results/honeycomb_cyclic_skew_tree_tail_inverse_20261211.md) preserves the exact graph-dependent tree factor in an entropy read.
- [Stable Green trace-class difference](https://github.com/eliottcassidy2000/math/blob/aefe90fffda1aa6f3b117bd5b30e9eeb93e865d7/05-knowledge/results/stable_reflection_green_trace_class_beta_slope_20261210.md) cancels the mechanically divergent terms before passing to a relative limit.
