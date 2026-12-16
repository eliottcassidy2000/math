# Exact phase windows near the power-four common-start minimum

For k≥2 consider the phases x_j=1/2+4^j u mod 1 for 0≤j<k. The [power-four circle law](https://github.com/eliottcassidy2000/math/blob/fae8797bfdd458e4284f947d86a4a0816f13bd4c/research/gilbreath-four-phase-power-amplitudes-fractal-circle-exponent.md) gives their minimum containing arc through 0 as d=(1−1/q)/6, q=4^(k−1). Here is the full set of reciprocal gap phases for any near-minimal length bound δ<1/5.

It is empty if δ<d. For d≤δ<1/5 write h=δ−d. The allowed x_0 are the real interval
    [ d−h/(q−1), d+min(δ/q,h) ]
and its negative, modulo one. In particular the total normalized phase measure is
    2[h/(q−1)+min(δ/q,h)].
For δ≤1/6, this is exactly 2q h/(q−1). Above 1/6, the positive endpoint changes slope because the last point rather than the first can hit the arc wall.

Proof. Any arc of length δ through zero has unique signed lifts in [−a,b] for some a+b≤δ. The recurrence says x_(j+1)−4x_j≡1/2 mod 1, and the bound δ<1/5 only permits ±1/2. Both signs would force 5(a+b)≥1, so choose reflection so the sign is −1/2. In terms of y=x_(k−1), the first point has x_0=d+y/q. It is positive because y≥−δ and q≥4. Iteration backwards expresses all other orbit points as convex combinations of y and the fixed point 1/6, and the sequence between x_0 and y is monotone. Therefore the containing interval is determined by just 0,y,x_0. For y<0 its width is d−(1−1/q)y, giving y≥−h/(1−1/q). For y≥0 the condition is y≤δ and d+y/q≤δ. The displayed x_0 interval follows. Conversely each y in the stated range generates a whole orbit in an interval of width ≤δ by the exact recurrence, so these conditions are sufficient. The two intervals are disjoint and u=x_0−1/2 is just a translation.

This fixes the local phase-density budget, not just the least arc. On an equally spaced p-point phase chart, the number of points in these two intervals is p times the displayed measure plus O(1), uniformly in k and δ; each interval count differs from its length times p by at most two. Such counting does not assert joint prime realization or uniform short-interval CRT estimates for growing k.
