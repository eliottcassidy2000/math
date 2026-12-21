# Exact phase-bank minimax at zero deficit, and its small-deficit stability

This addresses the opposite endpoint from the [log-Gamma phase-bank crossover](https://github.com/eliottcassidy2000/math/blob/1f756c6eaf38208203c56abb2222ef810cb4c71e/research/euclid-erdos367-pell-phase-bank-gamma-crossover.md). The [fixed-deficit proof](https://github.com/eliottcassidy2000/math/blob/07ee727831693f7fb5b4098c32c36b5c79f6bbdd/research/heraclitus-erdos367-pell-phase-bank-optimal-flattening.md) gives quadratic order, and the [local cusp argument](https://github.com/eliottcassidy2000/math/blob/7a8730c24fb37e9ca5ddcd77960233be6b30cbfc/research/cauchy-erdos367-weighted-phase-bank-local-cusp-obstruction.md) detects atoms directly. At the concentrated endpoint we can solve the full minimax problem, even for signed arms.

Write A=log(b/2)>0, B=log 2>0. The single-atom profile is periodic P(x)=exp(Ax)+(b−2)exp(−Bx) for 0≤x≤1; its endpoints agree. Let μ be a real bank of total mass one with at most M distinct arms, and F=P*μ. Let p̄=∫P. The exact minimum residual sup norm is
```
E_M(0) = p̄ [1/(M I(1/M))−1],
I(l) = (1/A+1/B) · 2 tanh(A l/2) tanh(B l/2)/(tanh(A l/2)+tanh(B l/2)).
```
The unique banks attaining the minimum are equal weights on an equally spaced M-gon, up to common rotation.

## Gap comparison

Let U=max F>0. Across a gap of length l between neighboring arms, F solves (D−A)(D+B)F=0. Its two boundary heights are at most U, so F≤U h_l, where h_l solves the same ODE with both boundary values one. This is the one-dimensional maximum principle: a positive interior maximum of the difference would have zero derivative and nonpositive second derivative, making (D−A)(D+B) of the difference strictly negative. Solving the two endpoint equations gives
```
∫ h_l = (1/A+1/B)(1−e^(−Al))(1−e^(−Bl))/(1−e^(−(A+B)l)) = I(l).
```
The harmonic mean is jointly concave and increasing on positive inputs (its Hessian is negative semidefinite); tanh of a positive multiple of l is strictly concave and increasing. Hence I is strictly concave, including at I(0)=0. Pad the list of gaps with zeros to length M and use Jensen: p̄≤U Σ I(l)≤U M I(1/M), with equality only at M equal gaps and endpoint heights U. Then the equal ODE pieces give equal derivative jumps, hence equal bank weights, since the jump of P' is nonzero.

The uniform bank attains the bound on U by its rotation invariance and the gap formula. The gap profile h_l is positive, strictly convex, with a unique interior minimum: both exponential coefficients in its endpoint solution are positive. The two chords from minimum to the endpoints bound it from above, giving interval mean at most the midpoint of the maximum and minimum. Therefore the upper deviation of the uniform bank dominates the lower deviation. The upper bound is exactly the lower bound on the two-sided norm, not merely an order estimate.

## Uniform small-deficit constant

Taylor expansion gives I(l)=l−AB l³/12+O(l⁵), so E_M(0)/p̄ = AB/(12 M²)+O(M⁻⁴). For a deficit phase distribution λ having at least 1−ε at the first atom (rotate it to zero), write g=P*μ−p̄. Then
```
(1−2ε)||g||∞ ≤ ||g*λ||∞ ≤ ||g||∞.
```
The upper bound is the probability contraction; for the lower bound subtract the remaining mass, at most ε||g||∞. Taking infima gives the same bracket on E_M(λ)/E_M(0) for either positive or real signed banks. Geometric weights have ε≤r; the tube-weighted j^κ r^(j−1) law has ε=O_κ(r) for fixed κ. Consequently **every joint limit r→0, M→∞** has the same sharp normalized constant AB/12, with no requirement on their relative rates. For b=3 this is 0.0234205830…, also checked by direct rotations for M=1,2,4,16,128,1024. The proof concerns the marked limiting model, not a uniform coupling at finite label count or an unrestricted Erdős #367 result.
