# At most one eventually periodic singleton column for six elementary rules

For each of Rules **30, 86, 90, 150, 154, 210**, the one-cell impulse can have at most one eventually periodic fixed spatial column. In particular, if the Rule 30 center were eventually periodic, **every other fixed column** would have to be aperiodic. This is broader than excluding periodic samples under the special assumption of alternating center. It does not prove aperiodicity of the center itself.

## Two periodic columns cannot hide an aperiodic intermediate register

Write the local rule as L XOR f(C,R), and assume f(0,R)=R. These are exactly Rules 30, 90, 150 and 210; reflect to get 86 and 154 as well. Vacuum stays vacuum and the leftmost occupied site of the singleton at time t is exactly -t. This follows by induction: outside the next light cone all inputs are vacuum, and at the new left edge the triple is (0,0,1).

Take an arbitrary column c(t) at site j as reference, with u(t) its immediate left neighbor. The inverse rule at any column is
```
left(t) = current(t+1) XOR f(current(t),right(t)).
```
At distance d>=1 to its left, the column z_d(t) therefore has the form
```
z_d(t) = u(t+d-1) XOR F_d(u(t),...,u(t+d-2); c(t),...,c(t+d-2)).
```
For d=1 the remainder vanishes. For the induction, the shifted current term introduces the next u bit, while the unshifted current and right columns use only older u bits and known c bits. Thus the coefficient of the newest input is always one.

If c and any z_d are eventually periodic (possibly with distinct periods), solve this relation for u's newest bit. The finite state of the previous d−1 bits and the common input phase makes u eventually periodic. Now adjacent columns u and c are periodic with a common period and **one common onset**. Repeated left inversion propagates this same onset and period to all columns to their left. The two corresponding half-rows then agree, but their leftmost occupied sites are different. The contradiction works for any two candidate periodic columns, by using the rightmost of the two as reference. The argument applies equally to any finite-support nonempty seed whose support has the same moving left edge.

Rule 90's center for the singleton is zero after time zero, by the evenness of the nontrivial central binomial coefficient. Rule 210 agrees with its entire singleton diagram because Rule 90 occupies only a single parity class at each tick and the two local rules differ only when center and right are both one. Rule 150's center is constantly one: the central coefficient of (X^(-1)+1+X)^t over F₂ obeys C_(2t)=C_t=C_(2t+1) by squaring and parity. Thus in these controls the center is exactly the unique eventually periodic fixed column (including the reflection of 210).

## The explicit information budget under Rule 30 alternation

Suppose the reference center alternates and is zero at the even ticks in the chosen time origin. Let y_j be its +1 site at even tick 2j. At site -d there is one selected phase z_j with exact form
```
z_j = y_(j+r) XOR Q_d(y_j,...,y_(j+r-1)),    r=floor(d/2).
```
Select the even ticks when d is odd and the odd ticks when d is even. For a direct check, the immediate left column at all ticks is c(t+1) XOR c(t) XOR m(t), where m(t) is the right neighbor masked to zero at c(t)=1. The preceding leading-bit proof gives the latest raw mask at t+d-1 with coefficient one and only older masks elsewhere. This latest tick is even at precisely the stated phase, so it gives the formula. It generalizes the [four- and eight-column identities](https://github.com/eliottcassidy2000/math/blob/5fdd1040916a6772114e3b623d4b11885e81be23/research/rule30-alternating-center-left-registers-at-four-and-eight.md).

Given N consecutive selected outputs and the initial r input bits, all N+r input bits are recoverable. If p_y and p_z count subwords of the stated lengths in the two tails, this gives
```
p_z(N) <= p_y(N+r) <= 2^r p_z(N).
```
So the selected phase at **every** negative site retains the same block-entropy rate as the +1 sample and is itself aperiodic in a hypothetical alternating singleton tail. This exact finite-information result uses the moving vacuum edge only to certify aperiodicity, not to obtain the factor map. It is consistent with the [seven-site periodic countermodel](https://github.com/eliottcassidy2000/math/blob/16e7905d1c7324483773a16afa8dd9debe331e5c/research/rule30-alternating-center-period-four-ring-countermodel.md), which has no expanding vacuum. It also avoids needing the [two-site hidden-odd-bit reconstruction](https://github.com/eliottcassidy2000/math/blob/55fa3d53fe4288ac7f9bdcbf58ca94f5ef6984bc/research/rule30-alternation-two-site-all-gap-readback.md) to propagate the one marked phase.

No finite right-strip optimization alone is a proof of the Rule 30 prize.
