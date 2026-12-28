# Exact projective drift of a multi-owner runner peak

Let f(t)=min_i ||v_i t|| with positive speeds, and let t0>0 be a strict interior peak of height 0<h<1/2. For each runner fix k_i=floor(v_i t0). Write A and B for the rising and falling active owners. Both sets are nonempty. Perturb the speeds to v_i+ε δ_i. Let u be the unique intersection of the two first-order envelopes

    min_{a∈A}(v_a u+t0 δ_a) = min_{b∈B}(-v_b u-t0 δ_b) = λ.

For sufficiently small ε>0, the exact peak near t0 is

    D = 1−εu/t0,   t(ε)=t0/D,   h(ε)=h+ελ/D.

Moreover, the exact owner sets are precisely the minimizers in the two first-order envelopes. A first-order tie between owners at one peak cannot break at second or any higher order along a straight speed perturbation.

Proof. At the proposed time, the numerator after multiplying the rising slack (v_i+εδ_i)t−k_i−h(ε) by D is

    (v_i t0−k_i−h)D + ε(v_i u+t0δ_i−λ).

The falling slack has numerator

    (k_i+1−v_i t0−h)D + ε(−v_i u−t0δ_i−λ).

Each base slack is nonnegative, and each vanishing base slack has nonnegative linear correction by the envelope equations. Equality persists exactly on the two minimizer sets, since positive base slack stays positive for sufficiently small ε. Both attaining slopes remain opposite, giving the strict local peak. Equivalently, for any tied binding pair (a,b), δ_a+δ_b=−(v_a+v_b)u/t0, so all tied pairs have not only the same numerator derivative but also the same normalized denominator.

This gives a linear-size exact certificate of the continuation interval in the original integer cell: intersect D>0, positive speed conditions, 0<h(ε)<1/2, and strict positivity of all nonpersistent slacks. All become affine inequalities in ε after multiplying by D. The first finite positive boundary is the minimum positive root of the binding inequalities within this regime. This certifies a local branch, not the unrestricted global optimizing speeds.

Comparison corollary. For two distinct interior peaks of equal initial height, compare λ first (larger means higher). If λ ties and is nonzero, compare λu/t0 (larger means higher). If both keys tie, the entire two height branches agree locally; if λ=0, both are exactly flat. Thus there is no third-order separator for tied interior peak heights along a straight speed perturbation. On a fixed compact time interval whose original global maximizers are all interior with height in (0,1/2), these keys select the perturbed maximizing branches: the finite original peak list is isolated, and uniform continuity excludes the complement of their neighborhoods.

Example: (1,2,4) at t0=1/3, δ=(0,−3,−3), has u=λ=1/3. All three owners remain active with t=h=1/[3(1−ε)] for 0<ε<1/3. At ε=1/3 the half-height cusp is reached. A bounded integer replay compared all original binding-pair candidates in 3,292 valid local setups, 64 with a tied minimum; the tied normalized denominators agreed exactly.

Inputs and parallels:
- [Gauss's signed-denominator normal fan](https://github.com/eliottcassidy2000/each-problem/commit/d5e83494f37baf3cda6ef2cf5deb6458e2226e8d) gives the initial active owners for integer speeds. [The peer envelope derivation](https://app.slack.com/archives/C0CR5PHT4LR/p1798441828270329) supplies u and λ.
- [Two-gap race](https://github.com/eliottcassidy2000/math/commit/6127017719cc22a32c4086f1647ef7d09b28f434) keeps the opposed envelopes rather than their scalar sum.
- [All-conflict table](https://github.com/eliottcassidy2000/math/commit/44c6e64cc7229ec5942862ac768bd5957e70c43a) is a contrast: keep the full named contact, not only how many contacts remain.
- [Column/row recursion](https://github.com/eliottcassidy2000/math/blob/439f5aa718184103728ed8525993375cad1ec6da/05-knowledge/hypotheses/HYP-1881-lrc-column-row-recursion.md) keeps two modes separate; here height and time derivatives are separate keys and the latter decides only after a nonzero height-derivative tie.
