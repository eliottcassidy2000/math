# A sharp perturbation test at the curvature-tail zero

The [paired-increment proposal](https://github.com/eliottcassidy2000/math/blob/3131497bef0d6ed233e37d4687da53ff879b3a1c/research/shannon-gilbreath-tangent-zero-fifth-order.md) can be put in an exact stability form. This is a deterministic comparison theorem for residual curves, not a construction of a prime-data curve.

Fix p>0. For a residual H=MU−G with the right slope and a sufficiently decaying weighted boundary at infinity, define the right-open weighted signed curvature tail by
```
T_H(D)=D^(-p)H'(D+)+pD^(-p−1)H(D)−p(p+1)∫_D^∞ U^(-p−2)H(U)dU.
```
This follows by integrating dG'=−dH' twice; it excludes a jump at D itself. With H_0 the Gaussian residual, write e=H−H_0. An exact, local and weighted error budget is
```
|T_H−T_H0| ≤ D^(-p)|e'(D+)| + pD^(-p−1)|e(D)|
               + p(p+1)∫_D^∞ U^(-p−2)|e(U)|dU.
```

Near the model zero D_k=s(k+a/k+O(k^−3)), on any fixed window |D−D_k|≤B/k, the model derivative is −D^(-p)G_0''(D)=(A+o(1))D^(-p−1), A=−sΔ''(s)>0. This is uniform because the window lies strictly within the first homogeneous branch for large k. If the displayed budget is at most ε_k k^(-p−2), uniformly on that window with ε_k→0, then the empirical tail agrees with the model sign outside |D−D_k|≤C ε_k/k within the window, for some fixed C. If the empirical tail is continuous, it has a zero within that bracket. Even with jumps it must have a sign transition within the bracket, but need not take the value zero. No uniqueness follows from this error budget alone.

The scale of the right-slope term cannot be improved on deterministic information alone. A smooth bump e(U)=c k^(-3) ψ(k(U−D_k)), where ψ is compactly supported with ψ(0)=0 and ψ'(0)=1, changes the slope by c k^(-2) at D_k. At that cut its value term vanishes, and its weighted integral term is only O(k^(-p−6)). So it changes the tail at leading zero-resolution scale despite having tiny value and negligible weighted integral. In particular an accurate cell average by itself is not a substitute for a cut-resolved right increment.

This does not assume that the actual prime sequence admits a residual with these bounds.
