# At finite precision the optimal arrow clock puts balanced clusters at the endpoints

December 10, 2026. Uses the [exact projected-noise overlap](https://github.com/eliottcassidy2000/math/commit/69a431db47bcda8594c697cdc4c3c4021e6b2823) to optimize the observation times. It gives the opposite design from the [exact-height adaptive clock](dickman_adaptive_quadratic_clock_threshold_20261210.md): rather than engineer tiny incommensurabilities, repeat independent readings as far apart as possible.

Let \(n\ge2\) readings have fixed normalized time span L, and retain independent uniform noise on each reading. In the finite-precision regime where the projected-noise formula is the leading constant, its error is minimized by putting \(p=\lfloor n/2\rfloor\) readings at one endpoint and \(q=\lceil n/2\rceil\) at the other, or vice versa. For strictly distinct times this gives an infimum approached by tight clusters. The statement minimizes the conditional overlap at **every** scaled height, so the same design minimizes the finite-ratio crossover error as well.

## Unfolding the noise overlap

Write normalized marked times \(0=s_0\le\cdots\le s_{n-1}=L\) and put \(v_0=0\). The density of the projected uniform noise is \(2^{-n}(2-\operatorname{range}(v))_+\), by the cited formula. Taking the smaller of its two shifts by \(\pm a s\), and writing it in layers, gives the error at scaled height a:
\[
 \mathcal B_s(a)=2^{-n-1}\int_0^2 \operatorname{vol}_{n-1} K_s(t,a)\,dt ,
 \qquad
 K_s(t,a)=\{v:\ |v_i-v_j|\le t-a|s_i-s_j|\ \text{for every }i,j\}.
\]
Indeed, a point lies in both shifted range balls at level t iff every pair satisfies the displayed constraint. If \(aL>t\) all clock designs yield zero volume. Otherwise work first with the strict case \(aL<t\).

For fixed t and a, Minkowski interpolation between the two sets of admissible v is admissible at the interpolated marks: apply the triangle inequality both to \(v_i-v_j\) and to \(s_i-s_j\). Brunn–Minkowski then says that \(\operatorname{vol}^{1/(n-1)} K_s(t,a)\) is concave as a function of the marks. Every mark vector with its first and last endpoints fixed lies in the convex hull of the clock vectors having every mark at an endpoint (the vertices of the sorted interval simplex are already of this form). Its volume is therefore at least the smallest volume among endpoint splits. To obtain a design minimizing the integral, it remains to show that the same split minimizes every layer.

## Exact endpoint volume and why the split balances

For p readings at 0 and q at L, put \(r=t-aL\). When \(0<r\le t\), the within-group difference limit is t and the cross-group limit is r. Anchor the minimum coordinate at 0, choosing its label, and write u for the largest coordinate. Reanchoring from \(v_0=0\) to this minimum label has absolute Jacobian 1. For \(u\le r\) every coordinate is admissible, contributing \(n r^{n-1}\). For \(u>r\), the minimum and maximum must belong to the same endpoint group. If that group has p labels, choose its two extremal labels in \(p(p-1)\) ways; the other p−2 coordinates are free in \([0,u]\), and each of the q opposite coordinates must lie in \([u-r,r]\). Interchanging the groups gives
\[
 V_{p,q}(t,r)=n r^{n-1}+
 \int_r^{\min(t,2r)}
 \Big[p(p-1)u^{p-2}(2r-u)^q+q(q-1)u^{q-2}(2r-u)^p\Big]du .
\]
Terms with a group size one and prefactor zero vanish. Endpoints 0 and r=t follow by continuity or directly.

For fixed \(u\ge r\), write \(w=(2r-u)/u\in[0,1]\) and remove the common factor \(u^{n-2}\). The summand is
\(p(p-1)w^q+q(q-1)w^p\).
By symmetry take \(p\ge q\). Replacing \((p,q)\) by \((p+1,q-1)\) increases this expression: the difference factors as
\[
 p\,w^{q-1}\big[2+(p-1)(1-w)\big]
 -(q-1)w^p\big[2+(q-2)(1-w)\big]\ \ge0
\]
for \(q\ge2\). Thus the balanced split wins simultaneously at every t and a. This is stronger than optimizing after integration over the height law.

## Closed coefficient and first examples

With \(\kappa_\theta=e^{-\gamma\theta}/\Gamma(1+\theta)\), combine the projected-noise formula with homogeneity \(V(t,r)=t^{n-1}V(1,r/t)\). The optimal small-noise equivalent is
\[
 \kappa_\theta\,\frac{\theta 2^{\theta-1}}{n+\theta}
 \left(\frac{\sigma}{Ld}\right)^\theta
 \int_0^1 z^{\theta-1}V_{\lfloor n/2\rfloor,\lceil n/2\rceil}(1,1-z)\,dz .
\]
For \(\theta=1\), at n=2 this is \(e^{-\gamma}(\sigma/(Ld))/3\); for n=3 it is \(7e^{-\gamma}(\sigma/(Ld))/24\), and for n=4 it is \(7e^{-\gamma}(\sigma/(Ld))/30\). For example at n=3 the endpoint volume is \(4r^2\) through \(r=1/2\) and \(4r-1\) thereafter, with integral \(7/6\); at n=4 it is \(\frac{16}3r^3-\frac43(2r-1)_+^3\), with the same integral.

For distinct marks the exact leading formula applies to each fixed clock. Letting its marks approach the balanced endpoint arrangement takes the infimum by continuity of the polytope volumes; it does not require any assertion of simultaneous uniformity for d-dependent collapsing gaps. Repeated times themselves are interpreted as independent measurement errors on the very same latent value.
