# Flat active arcs: exact equality test without scanning opening sizes

Use the [exact floor envelope and active-arc onset](https://github.com/eliottcassidy2000/math/blob/65d4439a1ede54227f83dbd34f38d117c427c515/research/gilbreath-two-batch-active-arc-rounding-onset.md). At the flat orders r=h(2h−1), h≥3, its continuous coefficient is the integer h. The following modular interval test computes exactly whether the integer optimum is hD, and gives a uniform explicit onset.

Write L=2h−1. The arc with L internal boundaries has term
```
t+h(D−floor(t/h)) = hD+(t mod h).
```
Therefore equality requires t=h z. Write z=L q+a with 0≤a<L. For a fixed a define a candidate interval of integers q≥0 by the inequalities
```
r q+h a ≤ hD;
rD−(r−1)(r q+h a) ≤ hD;
mD + [r−m(2m−1)] q + h a
      − m floor((2m−1)a/L) ≤ hD
   (1≤m and 2m−1<r).
```
Each inequality is a half-line, a constant test, or vacuous. Thus at most L integer intervals need testing. If one is nonempty the cost is hD; if none is nonempty the cost strictly exceeds hD. This is necessary and sufficient: substitute t=h(Lq+a) in the exact envelope. Even internal boundary counts are dominated by the preceding odd one, with the same matching cost.

## Explicit onset using whole sets of cuts

The continuous minimizing interval contains
```
rD/(4h+1) ≤ t ≤ rD/(4h−3).
```
To check this, the two endpoints are the crossings of the flat line with the adjacent odd arc lines. At each crossing all other arc lines are lower by strict quadratic concavity in their index. The all-erased line is absent at both endpoints since r=h(2h−1)≥4h+1 for h≥3, and the spent-cost line is no larger than hD. Convexity makes the whole interval optimal. Its length is at least r once
```
D ≥ ceil((4h+1)(4h−3)/4).
```
It then contains a multiple of r. At that opening size all floors in the envelope are exact, so the actual optimum is hD for every such D. For example at h=3 (30 alternating runs) the uniform sufficient onset is D=30. The modular test can give a smaller exact onset, without estimating inactive slopes or choosing a fake unique minimizer. This is a pure report-erasure theorem, not a prime-wall bound.
