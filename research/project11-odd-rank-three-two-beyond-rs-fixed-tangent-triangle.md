# Two beyond Reed–Solomon in odd rank three: a tangent triangle is optimal

The [one-finisher result](https://github.com/eliottcassidy2000/math/blob/main/research/project11-odd-field-beyond-rs-one-adaptive-finisher.md) uses a conic plus two points of one tangent for the first odd-field fixed exception. For every odd q≥3, at the *next* fault load 2e+s=q−1 (target distance q+1), the exact fixed rank-three bank has **q+4** labels, or (r+1)(q+4) raw reads at the shortest phase allowance. A conic and three external points whose pairwise joins are tangents give an explicit bank.

Use the conic (1,t,t²) for t∈F_q and (0,0,1). Add the three points
```
(0,1,1), (0,1,−1), (1,0,−1/4).
```
They are distinct and off the conic, including over F₃. The line through the first two is the tangent at infinity. The line joining the last point to (0,1,a), with a=±1, meets the affine conic at t satisfying t²=a t−1/4; the discriminant is zero. These three tangents are distinct. Consequently no line contains all three added points, and any line with two contains just one conic point. All other lines carry at most two conic points and one added point. A nonzero departure row therefore annihilates at most three marks. The distance is q+4−3=q+1, and all columns are physically distinct labels.

For the lower bound, a q+3-label bank at distance q+1 would place at most two marks on each projective line. That is impossible even without an odd-characteristic theorem: from one point of an arc, the q+1 lines through it can meet at most q+1 other arc points. Shorter banks are excluded by Singleton. Hence q+4 is sharp. The elementary arc-to-code correspondence is discussed in [Beelen, Glynn, Høholdt and Kaipa](https://backend.orbit.dtu.dk/ws/portalfiles/portal/140496960/BeelenGlynnHoeholdtKaipa_Copy.pdf). The [adaptive Singleton lower bound](https://github.com/eliottcassidy2000/math/blob/5870c6196da796b3dc33cd073b923999ff4944c5/research/project11-minimal-phase-mixed-faults-mds-regime.md) is q+3 completed labels here; some adaptive fault splits already attain it, but this note does not claim that all do.

For a finite cross-context interpretation, this is a three-mark tangent certificate: improving the fixed distance by one does not require a larger maximum line intersection. Instead keep the cap of three and place the new mark so its two interactions with the old off-conic pair are both tangent. This is not a claim about actual Witt calibration or admissible prime inputs.
