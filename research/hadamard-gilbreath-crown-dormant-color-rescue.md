# Dormant colors rescue the balanced crown, with a sharp second-order threshold

This extends the [full-palette cutoff](https://github.com/eliottcassidy2000/math/blob/a6f12f2281076da5138d273da7f29eb5569bc9a0/research/erdos-gilbreath-full-palette-central-binomial-cutoff.md): permit m total colors and fix q forbidden colors, so unused colors affect simplex ranks but not the marked component tree. Let L≥5, v=floor(L/2), w=ceil(L/2), B=binomial(L,v), a=wv, Q=q−2. Let T_m(n)=binomial(m+n−1,n).

The difference between the two scores after dividing by T_m(L) is
```
D(m) = R_m + Q S_m − (q−1),
R_m = T_m(w)T_m(v)/T_m(L),
S_m = T_m(w)/T_m(L).
```
At fixed q, D(m) is strictly increasing for every integer m≥max(4,q), since
```
D(m+1)−D(m) = v S_m/(m+L) · (w T_m(v)/m − Q) > 0.
```
Indeed multiplication of T_m(n) by (m+n)/m on incrementing m gives the identity, and v≥2, w≥3, so the parenthesis is positive. The limit is B−q+1. Thus q≥B+1 can *never* be rescued, however many dormant colors are added, whereas q≤B eventually balances. This strict statement includes q=B+1, where the limit is zero.

A second-order rescue location holds uniformly for q=B−j, 0≤j≤a−1, as L grows. Put d=j+1. Before the integer rounding and the requirement m≥q, the threshold is at
```
M = Ba/d − (a+L−1)/2 + O(L^4/B).
```
More precisely for a fixed sufficiently large absolute C and all integer m≥q, D(m)>0 if m exceeds Ba/d−(a+L−1)/2 by CL^4/B, and D(m)<0 if below by that amount. At the saturated palette q=B, this places the rescue around aB (rather than B), while for q=B−a+1 the transition is just below B by (a+L−1)/2. Between these, existence and uniqueness for the integer scan follow from the exact increment identity.

Proof of the error estimate. With c=a+L−1, use the exact factorization
```
R_m/B = product_{i=0}^{v−1} (1+w/(m+i))^(−1).
```
For m≥B/2, its logarithm is −a/m+a(L−1)/(2m²)+O(aL²/m³) by Taylor expansion, so R_m/B=1−a/m+ac/(2m²)+O(a c²/m³). Also Q S_m ≤ O(B²/m^v) there; as L grows we can take v≥5, and T_m(v)≥m^v/v!, giving explicitly O(v! B²/m^v), negligible below the stated error. Rearrange the main expansion as 1−a/(m+c/2)+O(a c²/m³). At m near Ba/d−c/2, the error in D divided by the slope Ba/m² is O(c²/m), hence O(L^4/B); the bonus error divided by that slope is bounded by O(v! B/(a m^(v−2))), also negligible. Evaluate at the two endpoints of the error window, then use monotonicity. For this endpoint comparison T_m(n) can be extended to real m by its rising-factorial formula, or the result can be rounded directly by evaluating the nearest integers outside the window (including when one endpoint lies below q). The exact rational sign test resolves all remaining cases.

The point is that dormant colors can repair the *distribution of available width* without changing the incompatibility palette, and the rescue itself has a nonzero shift from sharing the width factors. This is the finite tensor model, not a result on prime realization.
