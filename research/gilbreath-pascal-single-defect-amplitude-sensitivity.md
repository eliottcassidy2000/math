# A defect's position controls its factorial amplitude but not its total normalized mass

Use the [exact generating-function equation](https://github.com/eliottcassidy2000/math/blob/200ee5c0a947f821d2424d843ebe74997adf487d/research/gilbreath-positive-pascal-unrestricted-factorial-asymptotic.md) for the growing-order Pascal bank. This note concerns the response of that linear recurrence to a unit forcing at a named position, not the optimization problem with changed inequalities. Set α=1/e and use the same entire g with g(1)=0. Let F_m be the solution with zero initial value of
```
(1−t)F_m'=(1−t−e^(−t))F_m+t^m.
```
For m≥1 the response has total normalized mass F_m(1)=e, independent of m. But for fixed m its coefficient of t^n is asymptotic to C_m n^(−1−α), with C_m>0 and
```
C_m = m^α(1+O(1/m))  as m→∞.
```
The two limits are successive, not a claim uniform in n,m. Equal mass does not make two positions interchangeable.

Indeed replace J(u) in the linked solution by J_m(u)=e^(−g(u))u^m, with J_m(1)=1. The endpoint limit is 1/α, and the nonanalytic coefficient is
```
D_m=−1/α + ∫_0^1 [J_m(u)−1](1−u)^(−1−α)du.
```
For m≥1, J_m is strictly increasing on (0,1), because m/u>g'(u), and g'(u)<1. So D_m<0 and the same singular transfer gives C_m=D_m/Γ(−α)>0. The response series sums absolutely at 1 by its coefficient estimate, so its normalized sum is that endpoint limit even without a separate coefficient-positivity assertion.

Split D_m into the contribution with g omitted and the correction. By integration by parts, the former is −(m/α)∫_0^1 u^(m−1)(1−u)^(−α)du = Γ(m+1)Γ(−α)/Γ(m+1−α). The correction is bounded in absolute value by a constant times ∫_0^1 u^m(1−u)^(−α)du, since e^(−g(u))−1 is O(1−u). The beta integrals and the gamma ratio give the asserted estimate. Thus in the linear Pascal equation a perturbation with forcing t^m carries a position-dependent fractional weight even though its scalar sum forgets that position. A unit impulse in the unnormalized recurrence itself instead contributes forcing t^m/m!, so both its response amplitude and its normalized mass must be divided by m!.
