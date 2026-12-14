# Every bulk conflict has a low primitive Pythagorean layer

The [joint Berggren band law](https://github.com/eliottcassidy2000/math/blob/e6ff52f7a8393969bb118c9d88f7dcdada78e0b5/research/square_sum_center23_uniform_berggren_tangent_bands_20261214.md) counts a subcritical selected family. At a sufficiently large constant multiple of the critical scale HY≈M, a pointwise converse holds: **every** physical bulk conflict lies in at least one band, without having to distribute the conflicts or count their degrees.

Let x,y>0, x²+y²−z²=D for fixed positive nonsquare integer D, and R=√(x²+y²). For integer H≥5 with HD<R, there is an integral primitive Pythagorean direction (a,b,h) with h≤H, allowing the two axis directions, whose positive layer obeys
```
1 ≤ k=hz−ax−by < 2R/(H−3).
```
If the edge angle stays in a fixed closed subinterval of (0,π/2), the direction is nondegenerate for all sufficiently large H. In particular for any fixed angular and radial bulk of roots ≤M and H tending to infinity with H=o(M), it suffices to take Y=ceil(2√2 M/(H−3)). Every actual edge in that bulk is then recovered by the primitive Pythagorean bands. This says nothing about whether those edges form a matching.

Use the unit circle’s stereographic coordinate t=y/(R+x)∈(0,1). For a reduced fraction p/q in [0,1] its Pythagorean direction before reduction is (q²−p²,2pq,q²+p²). The exact angle identity is
```
1−cos(θ−θ') = 2(t−p/q)² / [(1+t²)(1+(p/q)²)].
```
Take Q=floor(√((H−3)/(1+t²))). Dirichlet's finite pigeonhole approximation in its |qt−p| form gives 1≤q≤Q and |qt−p|≤1/(Q+1); the bound follows by arranging 0,t,…,Qt on the circle and taking a smallest gap. Reduction can only improve the error. The numerator lies in [0,q] by nearest-integer distance. Its unnormalized hypotenuse obeys
```
q²+p² ≤ (1+t²)Q² + 2tQ/(Q+1) + 1/(Q+1)² < H.
```
For the primitive h≤q²+p², the angular loss satisfies
```
hR(1−cos(θ−θ')) ≤ 2R(qt−p)²/(1+t²) < 2R/(H−3).
```
The exact layer k is this loss minus h(R−z), and h(R−z)=hD/(R+z)<1 by HD<R. Hence k>−1; it is an integer, and k=0 would give (bx−ay)²=h²D, impossible for nonsquare D. This proves the bound. Axis directions require p/q=0 or 1, which is ruled out uniformly in an interior angular bulk as Q grows.

This is the pointwise counterpart of the [radial edge law](https://github.com/eliottcassidy2000/math/blob/f816b761b24f883ce7f22115459dfe0af245911a/research/square_sum_actual_conflict_radial_density_all_tangents_20261214.md): the limiting law describes the distribution of all the physical edges, while rational approximation here tells which bounded layer family contains each individual edge. The square-root denominator scale is essential because primitive tangent height is quadratic in a stereographic denominator.
