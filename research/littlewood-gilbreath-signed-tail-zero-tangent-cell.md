# The signed curvature tail crosses zero once per tangent cell

This is a refinement of the [phase-resolved weighted tail](https://github.com/eliottcassidy2000/math/blob/fb09712c39ee079f38681b55d9080526adf9cc69/research/gilbreath-corner-ledgers-phase-resolved-tail.md), at the phase where its leading term vanishes. It uses the [displaced-strip coefficient](https://github.com/eliottcassidy2000/math/blob/fcbf14e837b2e9c3244f4c852000d85b66a8a936/research/gilbreath-tangent-kernel-skew-and-fourth-order-tail.md) and the [all-orders centered parity](https://github.com/eliottcassidy2000/math/blob/fd7c4c528499a129b12154883298cc880f7e6c88/research/euler-gilbreath-tangent-kernel-all-order-parity.md). The comparison in the [gluing atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) suggests keeping the endpoint of the read separate from the accumulated signed cost.

Fix p>0; let s be the tangent scale, Δ the homogeneous branch, G the optimal value, α=−s²Δ''(s)/2>0, and μ=dG'. Define T(D)=∫_(D,∞) U^(−p) μ(dU), so the atom at D is excluded. For all sufficiently large integers k there is exactly one zero in [sk,s(k+1)). If D_k=s(k+u_k) is the zero and d_k the true switch in that cell, the tail is negative before D_k, positive on (D_k,d_k), then negative from d_k through the next tangent total. Moreover
```
u_k = c/k + d/k³ + O_p(k^−5),
c = p(p+1)/(24(p+2)),
d = p(p+1) Q/2 − (3η−p)c²/2,
Q = B_p/(p+4) − (p+3)/288,
η = s Δ'''(s)/(3Δ''(s)).
```
Here B_p is exactly the coefficient defined in the displaced-strip note. In all orders, only odd powers of 1/k occur in u_k. The interval of negative sign immediately to the right of sk is thus nonempty but has physical width s c/k to leading order.

## Exact sign logic

At both tangent boundaries T<0 by the [exact Peano identity](https://github.com/eliottcassidy2000/math/blob/191795133128382289b0b90ea9b2e4d3b305d68f/research/gilbreath-tangent-cell-exact-barycenter.md) against the strictly convex weight U^(−p). Inside either smooth branch T increases strictly because T' = −D^(−p)G''(D)>0. At the switch it jumps downward by the weighted positive atom. The entire right branch is therefore negative. On the left branch, with D=s(k+u), the exact gained tail is
```
T(s(k+u))−T(sk)
= 2α s^(−p−1) k^(−p−1) ∫_0^u A(v/k) dv,
A(z) = (1+z)^(−p) Δ''(s(1+z))/Δ''(s).
```
The gain at u=1/4 is of order k^(−p−1) and positive, whereas the starting deficit is of order k^(−p−2); 1/4 lies on the left branch for large k. Thus the unique crossing is on the left.

## A different parity for the crossing

Write h=1/k and u_k=h y_k. Divide the equality between the tangent deficit and the gain by 2α s^(−p−1) k^(−p−2). The exact left-hand side is ∫_0^(y_k) A(h²t) dt. The right-hand side has an all-orders expansion in h² by the centered tail law (the midpoint summation uses the usual [Euler–Maclaurin estimates](https://dlmf.nist.gov/2.10)). Its constant and first correction are c and (p(p+1)Q/2)h². Since A(0)=1 and A'(0)=3η−p, solving order by order yields the formula above. The derivative in y is uniformly bounded away from zero near c, so each finite-order inverse expansion inherits the corresponding error bound by the mean value theorem. This does not require convergence of the full asymptotic series.

For a check, take s=α=1, p=1, and the quadratic branch Δ(z)=Mz−(z−1)². Then the switch is exactly √(k(k+1)), c=1/36, d=−443/64800 (equivalently −0.00683641975308642), and the left-branch gain is 2 log(1+u/k)/k. Integrating the two exact quadratic pieces against −2U^(−3) gives (u_k−c/k)k³ approximately −0.00678534, −0.00682315, −0.00683273, −0.00683514 at k=10,20,40,80 respectively. The result concerns the Gaussian comparison atlas; it is not an estimate for consecutive primes.
