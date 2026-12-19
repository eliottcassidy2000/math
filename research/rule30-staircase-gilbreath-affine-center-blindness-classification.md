# Which affine controls share the staircase's invisible side?

[The exact Rule 30 staircase front](https://github.com/eliottcassidy2000/math/blob/a6c61ff7f53a972dfd671f71550858bf5edffe12/research/rule30-transparent-staircase-exact-defect-front.md) produces nontrivial right-hand perturbations that do not change the stationary center of the single-seed orbit. The [all-256 factor census](https://github.com/eliottcassidy2000/math/blob/d644c55d6e6cd4030cf604f517462f45d16caef0/research/rule30-gilbreath-gilbreath-parity-factor-census-256.md) identifies the 16 affine rules as the exact controls whose Gilbreath difference factor works at all depths. Here is their full **center-equivalence classification**, including finite horizons and any two initial rows. This is about the affine controls and comparison masks, not a claim about either center-column prize.

For a rule with local map A·left+B·center+C·right+K over F₂, take the difference h of the two initial rows. The following conditions are exactly equivalent to equality of their center traces through times 0,…,T:
- If A=C=0, require h(0)=0.
- If A=1,C=0, require h(−j)=0 for 0≤j≤T.
- If A=0,C=1, require h(j)=0 for 0≤j≤T.
- If A=C=1, require h(0)=0 and h(−j)=h(j) for 1≤j≤T.

In the two-sided case the independent comparison rows are the mirror pairs at distances 1 through T and the marked center. In the one-sided case the exact register is the named half-cone. Letting T tend to infinity gives the equivalences on complete bi-infinite tapes. This needs no finite-support hypothesis.

**Proof.** The constant K disappears upon taking the difference. At time t the coefficient of a seed at the extreme end of each active side is one, since reaching distance t requires all t steps in that direction. In the symmetric case the coefficients at j and −j agree, by reflection of the step words; no other position at distance t can occur. Induct from t=0 so that all earlier half-cone coordinates, or reflected sums in the symmetric case, have already vanished. Under that condition the only terms left at t are precisely the stated new bits. This proves necessity and sufficiency at every horizon without inverting any nonlinear rule.

**Comparison with the actual staircase.** In eight affine rules (C=0), every right-side append is invisible, regardless of whether it has a zero guard. In the other eight, *no* nonempty one-sided staircase can be invisible: the first altered center time is exactly the distance to the nearest append. Thus no affine control reproduces the Rule 30 combination of a transparent right-hand staircase and a guard-dependent failure of otherwise similar appends. In particular Rule 90, the symmetric parity control for Gilbreath, only hides reflected pairs, never a nontrivial purely right-hand append. On an actual Gilbreath strip, parity alone is still not integer height; the [cap-three contact-delay example](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-cap-three-single-contact-dyadic-delay.md) is a separate obstruction.

A precise next comparison is to classify guarded append families in nonaffine rules that descend only once through adjacent XOR. Such a family would be a closer control for the nonlinear seam than an all-depth affine rule.
