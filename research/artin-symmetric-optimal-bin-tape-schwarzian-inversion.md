# Symmetric optimal bins read a projective, rather than affine, inverse observable

The [symmetric mesh expansion](https://github.com/eliottcassidy2000/absolute-shtuka/blob/ccf778e441500ad2be5b954e2dc07842e2d39395/research/artin-reflection-symmetric-mesh-fifth-order-and-schwarzian-rigidity.md) identifies the fifth-order variance gain. The [left-sampled inverse experiment](https://github.com/eliottcassidy2000/math/blob/ec53b70449f162400e245f95196881fd57dd8eae/research/artin-optimal-bin-tape-reconstructs-centered-slope.md) asks a different question: what can an observer recover from the widths of exact minima? For symmetric sampling the answer is a projective invariant, with a different necessary marking budget.

Let H:[0,L]→[0,X] be the inverse square-root-mass coordinate of a positive C^7 weight. The price of [s,s+z] is
`C(s,z)=(H(s+z)−H(s))²/(H'(s)H'(s+z))`.
Set K=−Schwarzian(H)/6 and a=L/R. For any exactly optimal R-cell mesh with left endpoints s_i and increments z_i, uniformly in i,
[
 (a-z_i)/a^3 = (3/2)(K(s_i)-mean(K))+O(a).
]
The accompanying optimal cost M_R supplies the missing mean by
`lim (M_R−La)/a³ = ∫K`.
Thus the widths plus one scalar energy coefficient recover the Schwarzian. They identify H only up to a projective transformation. Marking one interior physical cut value, in addition to the two endpoint values, then recovers H and the weight.

## Pointwise recovery

The previous expansion bounds sum (z_i−a)^2 by O(a³) already before its final variance argument. Therefore each z_i=O(a) and is strictly positive for large R. Smooth Taylor expansion of the exact price and its partial derivatives gives
`C_z=2z+4K(s)z³+O(z⁴)` and `C_s=K'(s)z⁴+O(z⁵)`.
At an internal cut, stationarity is
`C_z(s_i,z_i)−C_z(s_(i−1),z_(i−1))=C_s(s_i,z_i)`.
Telescoping the O(a⁴) right sides shows that all z_i differ by at most O(a³), hence z_i=a+O(a³). In the right side now replace K'(s_i)z_i⁴ by a³(K(s_i)−K(s_(i−1))) with per-cell error O(a⁵). This gives
`C_z(s_i,z_i)=constant+a³K(s_i)+O(a⁴)`.
Insert the expansion and average across i. The discrete mean of K is its integral mean up to O(a). The announced width law follows. For the energy, sum C(s_i,z_i)=sum z_i²+sum K(s_i)z_i⁴+O(a⁴), use sum z_i²=La+O(a⁵), and use Riemann integration. This proves the scalar mean read independently of the fifth-order gain.

## Two independent losses

- **Widths alone lose the mean K.** For H linear and H a normalized increasing exponential with the same L and X, all mass meshes are identically equal-width at the optimum, for every R. Their exact per-cell prices are z² and sinh²(αz)/α² respectively, strictly convex in z, but K is 0 in the first case and α²/3 in the second.
- **Even every price loses the projective frame.** Postcomposition by any increasing pole-free Möbius map cancels exactly in C. With fixed endpoints 0 and X the residual family is M_t(x)=X t x/[X+(t−1)x], t>0; it preserves all prices and all optimal widths, and a single interior anchor determines t. Conversely identical Schwarzian implies that the respective pairs (H')^(-1/2), H(H')^(-1/2) span the same solution space of Y''−3KY=0, so H differs by a Möbius map. Thus the indicated single interior mark is sufficient and necessary in general after the endpoints are fixed. Recover f by f(H(s))=H'(s)^(-2).

This is an inverse experiment on the symmetric scalar envelope, not a change to the one-sided arithmetic proof or a comparison isomorphism of genuine shtukas.
