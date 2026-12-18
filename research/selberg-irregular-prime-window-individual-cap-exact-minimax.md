# Exact prime-cell minimax weights with unequal caps and no symmetry

The [symmetric hard-cap result](https://github.com/eliottcassidy2000/math/blob/daf332cf738bf4975e19b7299e9e02dd985f1924/research/selberg-symmetric-prime-cell-sharp-coefficient-cap.md) and the [sharp one-cell endpoint risk](https://github.com/eliottcassidy2000/math/blob/2c421027317c74d41b960705ccbdd6dec21be833/research/selberg-marked-prime-window-sharp-sampling-noise-tradeoff.md) combine into an exact rule for arbitrary named read sites and individual observation caps. This is prompted by [Shaibat's local average versus individual coefficient distinction](https://hexagonmath.org/2612.03803v1); it is independent of the fractional-degree claim.

Let 0≤p₁<…<p_N≤L, with admissible weights 0≤w_i≤c_i and ∑w_i=1. Assume ∑c_i≥1. For each gap following i samples (including outside gaps), use h_i=p_(i+1)−p_i, p₀=0 and p_(N+1)=L. Write f_i=∑_(j>i)w_j, so f₀=1,f_N=0, and put
```
l_i=max(0,1−∑_(j≤i)c_j),     u_i=min(1,∑_(j>i)c_j).
```
The exact worst squared error under unit derivative energy is max(A,B), where A=∑ h_i f_i² and B=∑h_i(1−f_i)².

## The clipping rule

For q∈[0,1], put f_i(q)=min(u_i,max(l_i,q)). Choose q so ∑h_i f_i(q)=L/2 if possible. If the left endpoint q=0 is already above L/2, choose q=0; if the right endpoint q=1 is still below L/2, choose q=1. Then w_i=f_(i−1)(q)−f_i(q) is minimax. This requires only two cumulative sums and a monotone, piecewise-linear scalar equation.

Proof: all feasible tails lie between l_i,u_i. These lower and upper sequences are both nonincreasing and each decreases by at most c_i at step i. Adding the constant sequence q by pointwise max and min preserves those two differential inequalities, so the clipped tails are feasible. The clipped point is the separate minimizer in every gap of ∑h_i(f_i−q)², which differs by a constant from (1−q)A+qB. If A=B there, every feasible max(A,B) is bounded below by that weighted sum and equality holds at the clipped point. At the exceptional endpoint q=0 the active objective is A; at q=1 it is B. The same argument applies. Reflection symmetry forces a permissible q=1/2, recovering the fill-inward description. If all gaps have positive length, the minimizing tails are unique by strict convexity.

For example take L=10, samples at (1,4,9), caps (1/5,3/5,3/5). The central level lies at q=8/25; tails are (1,4/5,8/25,0) and weights (1/5,12/25,8/25). Here balancing both geometric endpoints forces a level different from one-half, despite the two outer gaps having the same length. A single rigid symmetric average would miss this.

## Integral comparison in the same marked frame

If sites are integral and caps have denominator dividing Q, every breakpoint has denominator dividing Q. On a linear segment let S be the sum of physical gap lengths on which clipping is inactive. With S>0 the exact level has denominator dividing 2QS, hence ≤2QL. If the target lies on a plateau, or a boundary optimum is used, choose a breakpoint with denominator dividing Q. This gives a common rational lift of all weights on all the same sample marks; no independent rounding is used.

A second option if exactly the denominator Q is mandatory: round all the tails with a shared offset ξ uniform on [0,1), setting f'_i=floor(Q f_i+ξ)/Q. Monotonicity and the integral cap Qc_i ensure every rounded weight is feasible. The endpoints are unchanged. Each tail has the prescribed expectation and variance at most 1/(4Q²). Thus for each fixed geometric read point the expected squared error over this randomized design, under any one unit-energy disturbance, is at most the optimal continuous worst squared risk plus L/(4Q²). To see this, at that point bound the squared error by the squared norm of its derivative kernel for each draw; its expected squared norm is the optimal kernel norm squared plus the integrated tail variance. This is an expected-risk statement, not an error guarantee for each realization.

This resolves the finite hard-cap design without assuming a symmetric prime window. It does not supply the short-interval prime counts, the functional equation, or arithmetic Frobenius gluing.
