# Weak curvature in a compatible shear bank: first threshold and integer staircase

2026-12-11. Follows [Euler's exact quartet scan](https://app.slack.com/archives/C0CR5PHT4LR/p1796998947404109) and [Hadamard's fixed-curvature quarter-grid law](hadamard_cubic_gonality_penalty_exact_four_mark_dual_20261211.md). Here curvature is allowed to decay with bank size, and shear offsets are real. The limits refer to the second-scale minimax C after taking the shear-spacing limit at each fixed bank size. This is not a joint finite-D estimate.

For Q={0,...,K}, let
```
C_K(λ) = min_(deg P≤2) max_(0≤j≤K) [ λ/2−λ j + |λ² j³−P(j)| ].
```
We use λ>0; reflection gives C_K(−λ)=C_K(λ)+λ(K−1). The exact onset of any penalty above the individual endpoint is
```
C_K(λ)>λ/2  iff  λ>2/floor((K−1)²/4)      (K≥3).
```
At λ=κ/K² with κ>0 fixed,
```
lim K (C_K(λ)−λ/2) = (κ−8)_+²/32.
```
For κ>8 the maximizing interior positions divided by K tend to 1/4−2/κ and 3/4−2/κ. Thus the limiting marks shift together from quarters to the left, rather than merely rounding the fixed-curvature marks.

At the finer wall λ=(8+v/K)/K² with fixed real v,
```
lim K³ (C_K(λ)−λ/2) = max_(a∈Z≥0) 2a(v−16a).
```
The first positive term appears at v>16. The winning first gap switches from a to a+1 at v=16(2a+1), so the switchpoints are 16,48,80,112,..., starting at a=0. This resolves the integer boundary layer of the continuous parabola.

## Exact endpoint reduction and a geometric rounding rule

For a quartet with start j0 and gaps a,b,c, put L=a+b+c. The quartet formula gives its excess over λ/2 as
```
−λ j0 + aL/(a+c) [λ²bc/2−λ].
```
A positive excess forces a positive bracket; then move the start to 0 and increase b until L=K, strictly improving unless already there. As bc≤floor((K−1)²/4) with equality attainable at a=1, this proves the exact onset including the strict boundary. Equivalently, at fixed a, put S=a+c. The endpoint quartet excess is exactly
```
aK λ²/2 [ K+a−S−(Ka+2/λ)/S ] .
```
Thus it suffices to minimize S+M/S for M=Ka+2/λ over integers a+1≤S≤K−1. The difference at adjacent integers is 1−M/[S(S+1)]; clamp the crossing of S(S+1)=M to the admissible interval. This gives an exact alternative one-dimensional scan and a multiplicative rounding rule, rather than ordinary nearest integer in this coordinate.

## Continuum and critical-grid limits

Write X=(a+c)/K and f=a/(a+c). For λ=κ/K² the scaled excess K times the score is exactly
```
(κ²/2) f(1−f) X(1−X) − κ f.
```
The max over the continuous triangle is obtained at X=1/2 and f=1/2−4/κ if κ>8, and is zero otherwise (choose the endpoint alternative). The lattice approximates the interior optimum with error O_κ(K⁻²) in this scaled score by rounding the gaps, since the first derivative vanishes. This proves the limit and the stated marks.

At κ=8+v/K, positive excess implies 2/λ<bc≤(K−a)²/4, so a is bounded in terms of fixed v. The same inequality forces b,c=K/2+O_v(√K). Consequently aK/(a+c)=2a+o(1), and
```
K³ [λ²bc/2−λ] ≤ v−16a+O_v(K⁻¹).
```
For each fixed a the upper expansion is achieved to O_v(K⁻¹) by taking b,c as equal as the grid allows. The exact maximizer at fixed a has a+c=√(Ka+2/λ)+O(1)=K/2+O_v(1) by the rounding rule, so the resulting convergence also has error O_v(K⁻¹), with the zero endpoint alternative included. Finally, adjacent linear scores cross where 2a(v−16a)=2(a+1)(v−16(a+1)), proving the staircase. An exact scan at K=32768 gives first-gap sequence 1,1,2,2,3,6 at v=17,32,49,64,81,200, agreeing with these intervals.
