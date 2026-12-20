# Sharp finite-Lp constants on both sides of the Ferrers overlap crossover

[Euler's L1 constant](https://github.com/eliottcassidy2000/math/blob/8b2182c40eeecd2d9dd60fa84b83f3849285d5a7/research/euler-ferrers-jump-truncation-sharp-constant.md) is independent of how the two depths tend to infinity. For p>1, the two limiting regimes have different scales and constants. The [sharp bounds](https://github.com/eliottcassidy2000/math/blob/cee697f181d4b884223911ea42e4883f4d6beb95/research/gilbreath-ferrers-jump-truncation-sharp-lp.md) can be upgraded to exact limits.

Let q(v)=Q(v/3), ell=2/9, g=5/72, delta=(3/8)^n, and E_m be the omitted jump contribution on v in I=[1/3,1], with the baseline and wrap retained. Take m,n to infinity. Fix 1<=p<infinity. If delta 3^m -> 0, then
```
||E_m||_p^p / [delta 3^m 8^(-mp)]
 -> 4(8g)^p / [(p+1)(1-3/8^p)] * integral_I q(v)^(p+1) dv .
```
If delta 3^m -> infinity, then
```
E_m / [delta (3/8)^m] -> 8 ell q(v)^2 in Lp(I),
```
so the normalized p-th power tends to (8 ell)^p times the integral of q^(2p). At p=1 the constants coincide, since 4(8g)/(2(1-3/8))=8 ell. No claim is made here at a finite nonzero crossover ratio or for the overlap sup norm, where exceptional phase windows may matter.

## Many jumps inside one window

Let mu_m assign mass equal to each deep jump height divided by (3/8)^m at its marked phase. Euler's exact cell mass rule couples mu_m to the uniform density ell/3 on [0,3] by moving each cell's mass within its own length 3^(1-m). The normalized contribution at a continuity phase v is, up to o(1),
```
(8/delta) integral_(u>v) [q(v)-(u-v)/(6 delta)]_+ d mu_m(u).
```
This follows from the mean derivative of the clipped square and a(v)->1/2. The phase-height error is controlled by the oscillation of q in the window plus the largest omitted jump, both o(1) at a continuity phase. The local mass in a window of width O(delta) is O(delta+3^-m), so these errors remain o(1) after normalization. Replacing mu_m by its uniform partner adds O(3^-m/delta): on the small support each translated point changes the Lipschitz kernel by O(3^-m/delta), and the moving discontinuity at the left endpoint costs at most one cell of mass. With u=v+3 delta b, uniform integration then gives 24(ell/3) integral_0^infinity [q(v)-b/2]_+ db = 8 ell q(v)^2. The uniform overlap bound supplies domination for finite Lp.

## Isolated strips for any fixed number of omitted levels

First retain only omitted levels j=m+1,...,m+K, with K fixed. Their jump locations are distinct grid points with minimum spacing at least 3^(1-m-K), so their O(delta) support strips are disjoint for all sufficiently large m. A depth-j jump has height g*8^(-(j-1)). Its clipped-square kernel, after dividing by its jump height, converges uniformly on the local b scale to 8[q(v)-b/2]_+. Therefore the unnormalized integral of the p-th power of that strip is, up to little-o of delta times its height to the p,
```
6 delta 8^p /(p+1) * q(v)^(p+1) * (jump height)^p.
```
At depth j, the marked points equidistribute with count density (2/3)3^(j-1) per unit phase. Endpoint strips contribute a vanishing fraction. Riemann summation at j=m+1+k gives the ratio (3/8^p)^k; summing k=0,...,K-1 gives the truncated geometric series in the constant.

Finally the deeper remainder, after normalization of the Lp norm, is bounded by a constant times (3^(1/p)/8)^K by the sharp Lp truncation estimate applied to m+K. Its triangle-norm contribution tends to zero as K grows (first take the joint limit for each fixed K). This proves the isolated-strip limit without assuming disjointness of the infinitely many strips. Both regimes concern the synthetic phase readout, not actual prime gaps.
