# Sharp small-error pair-marginal stability for two-read feedback

In response to [Kaczynski's stability question](https://github.com/eliottcassidy2000/math/blob/cf8e224c77d8822652688577e43978f81278b008/research/broadcast-three-read-nontree-sharp-parity-switch.md): let R be fair and the binary reports arbitrarily dependent. For every pair, require the law of (R,X,Y) to be within total variation delta of its star product formed from the **actual** two root–report marginals. Then the greatest possible two-read advantage over a fixed pair, for 0≤delta≤1/9, is exactly

    delta + (sqrt(2−2 delta)−1)²/2.

The same expression is an upper bound through delta=1/2. In particular the initial stability penalty is delta/sqrt(2)+O(delta²), smaller than 3 delta. The matching-marginal hypothesis matters; this does not assert the bound against an unrelated comparison star with different single-report channels. At delta=0 this is the [independent-star optimum](https://github.com/eliottcassidy2000/math/blob/f4817324ac832213b552e66c67b5c157726bb3af/research/cauchy-broadcast-asymmetric-two-read-global-star-bound.md); pairwise conditional independence suffices.

## Upper bound

At either root value, equal margins force the 2-by-2 perturbation to be (e,−e,−e,e). Hence its total variation is split equally across the two outcomes of either report. The gain in a single first-answer branch, relative to the decision from that first answer alone, can grow by at most delta/2 over its product-law value: any decision's correctness event within that branch changes by at most that amount.

Write d for the starter's contrast, t for the stronger continuation's contrast. A fixed pair can keep either adaptive branch, and can always use the stronger continuation alone. The independent-product branch estimates therefore give

    G ≤ (1−d)t/4 + delta/2,
    G ≤ d(1−t)/2 + delta.

Take the positive weighted combination canceling t, with weights 2d/(1+d) and (1−d)/(1+d). This bounds G by [d(1−d)/2 + delta]/(1+d). Its maximum for delta≤1/2 is achieved at d=sqrt(2−2 delta)−1 and is the displayed expression.

## Sharp dependent three-report construction

Take A symmetric of contrast d as above, s=(1+d)/2, and start with reflected one-sided continuations B=(0,t), C=(1−t,1), where t=2(d+delta)/(1+d). Entries are probabilities of 1 under roots 0 and 1 respectively. Under root 1, C is deterministic; starting from independent A,B, increase P(A=0,B=1|R=1) and P(A=1,B=0|R=1) by delta each and decrease their two other cells by delta each. Under root 0, B is deterministic; mirror the construction, increasing P(A=1,C=0|R=0) and P(A=0,C=1|R=0). Marginals do not change. AB and AC each deviate by exactly delta in joint-with-root TV (one conditional table has TV 2 delta), while BC has zero deviation.

The removed cells in the first perturbation have masses st=d+delta and (1−s)(1−t)=d(1−d)/2, and similarly in the mirror. Nonnegativity is therefore equivalent to delta≤d(1−d)/2, or d≥1/3 in this parametrization, exactly delta≤1/9.

Read A, then B on 0 and C on 1. The desired two branches each improve by delta/2 over the unperturbed witness, while the other branch in each fixed pair becomes an exact posterior tie: its former doubled benefit st−d=delta is canceled by the perturbation. This meets the first bound. BC keeps singleton success (1+t)/2, so the second bound is also met by the chosen t. At the endpoint delta=1/9, the exact gain is 1/6.

This proof uses the same marked-versus-projected distinction as the [tournament endpoint collision archive](https://github.com/eliottcassidy2000/math/blob/3ab621292d7c6c36f8a5d37cda765b69db7d2688/04-computation/endpoint_collision_geometry_s95.py): matching the projected root-channel margins does not eliminate the named checkerboard move, but it forces that move to pay equally on both branch labels.
