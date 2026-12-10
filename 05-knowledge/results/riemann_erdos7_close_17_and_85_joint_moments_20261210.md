# Two more Erdős #7 cofactors excluded by a sharp joint-moment bound

In the seven-extra double-35 chart of a hypothetical distinct
odd cover with v₃(lcm)≤2, the final cofactor **cannot be 17 or
85**. The [preceding retuning](erdos7_retune_two_late_fibres_erdos_20261210.md)
left those two values in the nonsmooth bank. The remaining
nonsmooth alternatives are
```
11, 13, 55, 65, 77, 91, 275, 385, 455.
```
This does not eliminate the smooth options, the other
seven-extra branch, or the general Erdős #7 conjecture.

## 1. A sharp moment envelope for discarded states

For a positive threshold t, suppose a positive measure μ on
nonnegative x has upper bounds M_r on its raw moments
of orders r in a finite set of nonnegative integers containing
3 (include r=0 if a mass bound is available). Write
`H=∫(x−t)_+ dμ`. If H>0, introduce the probability measure
`dν=(x−t)_+ dμ/H`. Then
```
M_r ≥ H E_ν[f_r(x)],       f_r(x)=x^r/(x−t),       x>t.
```
Every f_r is convex: for r≥1 use polynomial division
`x^r/(x−t)=x^(r−1)+t x^(r−2)+…+t^(r−1)+t^r/(x−t)`;
the r=0 reciprocal is also convex. Jensen applied to all
the moments at once allows the entire hinge loss to be
realized at one x, with no increase of any moment bound.
The resulting sharp continuous upper bound is
```
max_(x>t) (x−t) min_r(M_r/x^r).
```
The reverse inequality just places mass min_r(M_r/x^r)
at that x. If the missing variable is integral, take
the polygonal interpolation of each f_r on the integers
strictly above t before applying Jensen. The exact
discrete envelope is then attained by a measure supported
on at most two consecutive such integers. On each unit
interval the reciprocal objective is a maximum of affine
functions, so only endpoints and line crossings are needed.
The result also works on a known sparser ordered support,
with “consecutive” interpreted in that support.

For this replay the useful closed forms use moment 3 with
moment 1 or mass. For `I=M_1`, `J=M_3`, the joint
`(1,3)` bound is `4J/(27t²)` if `J/I≤9t²/4`,
and otherwise
```
I − t √(I³/J).
```
With `A=M_0`, the analogous mass–third bound is
`4J/(27t²)` if `J/A≤27t³/8`, and otherwise
```
(A² J)^(1/3) − t A.
```
In either case this follows by observing that the cubic
constraint first dominates at the indicated crossing,
while the associated cubic hinge contribution peaks at
`x=3t/2`. In fact the minimum of the two closed forms is
sharp when all three moments 0,1,3 are given: use
`x=max(3t/2, √(J/I), (J/A)^(1/3))`.
A zero bound on either relevant positive moment is handled
by the zero hinge bound. The replay also takes the
independent second-moment bound `M_2/(4t)`.

## 2. Exact application to the last marked prime

Use the four unchanged smooth-survivor reference laws and
marked-fibre envelope from the
[double-35 hinge proof](erdos7_last_mixed_slot_hinge_erdos_20261210.md).
No geometry or passage to the untruncated distribution
is changed. At each prime p=11,13,… of the finite
calculation, put `t=δ_p(p−1)`. For the primary loss,
evaluate retained states exactly, and apply §1 to the
positive residual comparison measure. Its zeroth bound
is 1 minus the retained mass; for the higher moments
subtract the retained moments from the propagated
upper bounds. The added marked contribution on the 17
fibre is still evaluated using the established common-hinge
increment, not by subtracting independent upper bounds.
The two tags are `(0,0)` and `(1,0)`, corresponding
respectively to 17 and 85.

For the second moment the local independent transition
multiplier is
```
E[(1+E_p)²]=1+(3p−1)/[(1−δ_p)(p−1)²].
```
This follows from the distorted geometric distribution's
first two moments, and propagates the exact product moment
in the same manner as moments 1 and 3. The initial shifted
second moment at shift z is
`z²+2z/(p−1)+(p+1)/(p−1)²`.
Each square-root or cube-root operation is outward rounded
as an integer operation on the fixed-point endpoints; in
particular a subtracted square root is rounded down.
The explicit extension from 10⁵ to 10⁶ and the certified
remote third-moment estimate are unchanged from the
retuning proof.

The [standalone exact replay](../../04-computation/riemann_erdos7_joint_moment_replay_20261210.js)
uses δ₁₁=.300, δ₁₇=.310 and the same remaining distortion
schedule. It keeps exact downward-rounded retained
state masses through D=8192 on the first three charts
and through D=32768 in the fourth, which previously
prevented the exclusion. In the fourth chart the positive
absolute margins are greater than 1/10000 for 17 and
1/5000 for 85. The signs of all eight comparisons,
including these strict thresholds, are checked with
integers. No numerical optimization or floating-point
rounding enters the certificate.
