# How much can interleaving save on a fine finite deadline bank?

[Five sparse deadlines can favor interleaving](https://github.com/eliottcassidy2000/math/blob/b4a5ae37531c035446ee877aab0e53ceb2e76f75/research/gilbreath-deadline-finite-noncontiguous-label-gap.md), even though [equal log intervals are the only continuum optimum](https://github.com/eliottcassidy2000/math/blob/093ee7159d850b05ac0186701a4170c4c14b3b91/research/littlewood-gilbreath-deadline-compact-cell-capacity.md). The difference is quantitatively controlled by the mesh, without counting alternations or assuming regular spacing.

Let the finite log bank include the endpoints 0,T, and let Δ be its largest gap. For a nonempty cell, its score means exponentiated capacity minus one, equal to the sum of g of its internal log gaps. Let H be the least possible maximum score over all assignments to at most k labels. Then
```
T/(ek) − η ≤ H ≤ T/(ek),      η = (Δ/e)(1+T²/8).
```
The same upper bound works with contiguous labels, so allowing interleaving can save at most η nats as well. For fixed span, a mesh o(1/k) preserves the continuum first-order minimax constant even when k grows.

## One label at a time

Expand each bank point to its closed Voronoi interval, truncated at the two endpoints, and give that interval the point's label. Adjacent intervals intersect only at endpoints, which do not affect their measures or closures. Write K_i for the union for one label. Its new score is |K_i|/e plus the positive gap scores of K_i inside its span, by the compact-cell formula.

For each gap of length t in the original label, the adjacent intervals cover a total a≤Δ of the gap, with a≤t. The contribution changes from g(t) to a/e+g(t−a); g(0)=0. The initial and terminal half-cells of the label add at most Δ/e together. Therefore the score increase for any one label is nonnegative and at most
```
Δ/e + Δ Σ_gaps (1/e − g'(t)).
```
Here concavity bounds the increment by a(1/e−g'(t)). From the [exact log kernel and gap loss](https://github.com/eliottcassidy2000/math/blob/930dd3cede44c40da6051419696f621c20e67fa5/research/littlewood-gilbreath-deadline-log-grid-sharp-capacity.md),
```
e g'(t) = (e g(t)/t) · (x/sinh x)²,        x=t/2.
```
The two factors are at most 1 and within t²/24 and t²/12 of 1 respectively, by the loss bound and the sinh inequality in that calculation. Hence 1−eg'(t)≤t²/8, and Σ t²≤T² for the gaps of a single label. This proves the per-label bound η. The expanded labels form a continuum partition, so some expanded score is at least T/(ek); this proves the finite lower bound. Labeling by equal contiguous log intervals proves the upper bound. On grids where every point gets its own label the finite score is zero, showing that the general comparison cannot have error o(Δ) uniformly in k.

## Quantitative rigidity for dense banks

If a k-label bank has worst score ≤T/(ek)+ε, then each expanded cell has length at most T/k+e(ε+η). Because the expanded lengths sum to T, the excess above the mean balances the shortages. Also
```
Σ_(all interior holes of expanded cells) g(hole length) ≤ k(ε+η).
```
For this, sum the expanded score formula and cancel the total length term T/e. By concavity g(t)≥g(T)t/T for 0≤t≤T, so the same bound controls the total geometric length of holes, with factor T/g(T). Sparse finite counterexamples can interleave, but dense near-optimal banks have a small total hole length when k(ε+Δ) is small.

This concerns deterministic input logging in the supplied synthetic channel, not arbitrary output reconstruction or real prime data.
