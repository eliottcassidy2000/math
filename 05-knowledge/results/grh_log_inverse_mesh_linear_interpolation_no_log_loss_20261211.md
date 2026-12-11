# Linear interpolation removes the logarithmic mesh loss in the fixed-profile tail inverse

Extend [Gauss's finite logarithmic bank](https://github.com/eliottcassidy2000/math/commit/940c069927f872b67b4b9ed0eb4fbe471d17d996). Let a=K*rho with K(x)=½ log|(1+e^x)/(1-e^x)| and 0<=rho<=M. Suppose we only know the samples of a on a log mesh of maximum spacing h<=1/2 including the endpoints of the observation window. Then linear interpolation has error **O(Mh)**, not O(Mh log(e/h)). In particular the same inverse estimate, with sample deviation delta and half-width D>=2, becomes

    |rho(t0)−c| <= C [ M epsilon + (delta+Mh)/epsilon + M exp(−2D) ].

After taking epsilon on the square-root scale, a mesh of spacing on the order of delta/M is sufficient; the logarithmic oversampling is unnecessary. This conclusion is for the fixed profile, not an optimizer interchange or a GRH proof.

## Kernel estimate with the first moment canceled

For 0<=theta<=1 let

    F(x) = K(x−theta h) − (1−theta)K(x) − theta K(x−h).

Its L1 norm is O(h), uniformly in theta. On |x|<=2h, write K(x)=−½ log|x|+R(x), with R bounded smooth near zero. The coefficient sum is zero; in the singular part scale x=h y, so every log h term cancels. The three translated logarithms have uniformly bounded absolute integrals on the resulting bounded y-domain. This gives O(h) in the near region (enlarging the fixed domain when h is near 1/2).

Outside |x|<=2h, both the constant and linear Taylor terms cancel. On 2h<|x|<=2, |K''|<=C/|x|² on all relevant translate intervals, so the integral is O(h² int_(2h)^2 x^−2 dx)=O(h). Farther out |K''| decays exponentially and the contribution is O(h²). The analogous bound uses the actual length between adjacent observations if it is smaller than h. Applying this signed linear functional to rho gives a uniform interpolation error at every point between the two samples. Linear interpolation of the two sample deviations itself stays at most delta; invoke Gauss's inverse with this improved area error.

## Optimality of the area interpolation order and a smoother variant

For rho(x)=1 on x<0 and zero on x>0, a'(x)=−K(x), so at the right of zero a(x)=a(0)+(x log x)/2+O(x). In fact the O(x) is a linear term plus O(x³) by the analytic expansion of K at zero. At the midpoint of [0,h] the linear interpolant differs from a by (log 2) h/4+O(h³). The tail-monotonicity condition that e^−x rho(x) decreases still holds. If an atom-free tail is required, replace the jump by a decreasing transition of width h³; its area changes by O(h³ log(1/h)) uniformly, so the example persists. Thus the linear-in-h order is real, not an artifact of the bound.

If rho is uniformly Hölder of exponent 0<alpha<1 in the log coordinate, improve the interpolation error to O([rho]_alpha h^(1+alpha)). Indeed F has integral zero, so subtract rho at the observation point. The same estimates with the weight |x|^alpha give h^(1+alpha); the far integral is O(h² int_(2h)^1 x^(alpha−2) dx). For alpha=1 the bound is O([rho]_1 h² log(e/h)). No extra regularity is needed for the main O(Mh) conclusion.
