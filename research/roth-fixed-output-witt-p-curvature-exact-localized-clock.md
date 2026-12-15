# The fixed-output Roth tangent has its own exact Witt p-clock

The [fixed-output tangent](https://github.com/eliottcassidy2000/absolute-shtuka/blob/740d41afdc92146c33d0179236e8bd2d21c63e6d/notes/roth-fixed-output-tangent-exact-form-divisor-pole.md) differs from the [compensated output-moving p-clock](https://github.com/eliottcassidy2000/math/blob/9783b00e4749b31b2fb646efc231005a6fcb3505/research/absolute_shtuka_roth_compensated_derivative_exact_p_clock_20261215.md). Inverting the form, rather than moving Z, gives a second exact clock on the source graph. This proves identities of operators and not preservation of the unlocalized bounded terminal rows.

Work at a good prime p>d of the homogeneous degree-d form F on the chart where the heads of X,Y and W=F(X,Y) are units. Write T=X/Y and f(T)=F(T,1) as a Witt polynomial. For every Witt scalar a with nilpotent increment from 1, define the lift
```
  T ↦ aT,  W ↦ W,  Z ↦ Z,
  Y ↦ Y · ( f(T)/f(aT) )^(1/d),   X ↦ (aT)·Y_new .
```
Take the unique dth root congruent to 1 modulo the nilpotent parameter ideal. It exists because d is a unit; the kernel of Witt reduction over a nilpotent ideal is nilpotent at finite depth. The cocycle telescopes under multiplication of a, so these lifts commute and compose. They fix the whole Witt difference Z−W even off the graph. For a=1+[ε] the coefficient of ε has logarithmic inputs y f_y/(d f) and −x f_x/(d f), exactly the fixed-output tangent in the linked note.

Define D_j by a=1+V^j[ε], j<n, with D_j=0 for j≥n. In (T,W,Z) coordinates it is the same multiplicative Witt scalar clock on T. Formally the change of variables is étale: from (T,W) recover Y by Y^d=W/f(T), with d and Y units. In coordinate rings the positive Y Witt coordinates are uniquely solved successively by unit linear terms; the head obeys the ordinary finite étale equation. Derivations and their pth powers therefore extend uniquely to the original chart. The scalar computation gives
```
  D_0^p = D_0 + D_1,     D_j^p = D_(j+1) for j≥1.
```
For instance D_0^p−D_0 is the *first vertical slope move*, not zero, even though on raw heads D_0^p=D_0 and on every output coordinate D_j=0. At length two it gives D_1(T_1)=T_0^p and D_1(T_0)=0. This is the exact counterpart of the compensated clock, with no price on output motion and with the form divisor still excluded. It cannot turn the rational pole into an unlocalized polynomial operator.

The [weighted staircase](https://github.com/eliottcassidy2000/translations/blob/main/absolute-shtuka/weighted-elimination-marked-staircase.md), [missed-interaction atlas](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/hidden-mixed-direction) and [problem docket](https://github.com/eliottcassidy2000/each-problem/tree/main/absolute-shtuka) motivate keeping the vertical return rather than just the head action. The [442 ledger](https://github.com/eliottcassidy2000/numerology/blob/a905fa7c1e515844f8790e821c3f33aeec95fae1/442/roth-aligned-donor-checks-and-cassini.md) is only a cross-reference prompted by the aligned donor experiment; the latter is a different, polynomial boundary question.
