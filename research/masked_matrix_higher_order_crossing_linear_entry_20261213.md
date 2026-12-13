# A multiple power-sum root makes a reliability crossing enter on a smooth trajectory

The [simple-root square-root entry law](https://github.com/eliottcassidy2000/math/commit/1ccc7beacf5dc885cac182d652edf6865b5170af) has a sharp degeneracy distinction. In the same local symmetric-block model, a width-power root of odd order m≥3 enters on an explicit analytic trajectory, not a square-root trajectory. Actual integer masks realize every such order.

Write F_i(t,D) and R_i(e,D)=inf_(t≥0)(F_i(t,D)+2et) as in the source, with D>1. Let s*=2/D*∈(1,2) be a power-sum root of order m≥2, meaning the difference Σx_j^s−Σy_j^s vanishes to that exact order. Equal square sums are assumed. Because the common normalization is positive, F_X−F_Y has the same order in t at
[
t_0(D)=(s_*D-2)/(2-s_*),
]
which solves 2(1+t)/(D+t)=s*. For D>D* this is positive. The two dual functions and their first derivatives coincide there. Thus the two rates are *exactly equal* at
[
e_0(D)=-\partial_t F_X(t_0(D),D)/2
       =-\partial_t F_Y(t_0(D),D)/2.
]
When the block distributions are nonuniform, the dual functions have positive curvature there (Gibbs variance). This makes t_0 the unique optimizer for both sides at e_0. The trajectory extends analytically to D=D*, where both saturation exponents coincide. In particular e_0(D)=e_0(D*)+O(D−D*) rather than a nonzero square-root shift. Relative to each moving saturation exponent, the displacement is sharper:
[
E_i(D)-e_0(D)
=\frac{F_{i,tt}(0,D_*)}{2}\frac{s_*}{2-s_*}(D-D_*)+O((D-D_*)^2).
]
Both masks remain unsaturated at the crossing for D>D*.

For m≥3 the rate difference at fixed D has exactly the same vanishing order m at e_0. Indeed if t_Y(e) optimizes Y, the difference of first derivatives at t_Y is O((t_Y−t_0)^(m−1)), so strict positive curvature gives t_X−t_Y=O((t_Y−t_0)^(m−1)). Evaluating the X rate at t_Y instead of its own optimizer incurs a quadratic objective error, O((t_Y−t_0)^(2m−2)), strictly higher order than m. The difference is therefore F_X(t_Y,D)−F_Y(t_Y,D) to leading order, and t_Y−t_0 has a simple zero at e_0 by the inverse-function theorem. Odd orders m≥3 are true crossings; even orders m≥4 are tangencies.

**Integer examples at every order.** Expand P(z)=(z−1)(z−2)(z−4)(z−3)^m in integer coefficients. For each j, put blocks of width 2^j on the + side or − side according to the sign of its coefficient, with multiplicity its absolute value. Then the power-sum difference is P(2^s). The roots at 1,2,4 in the z-variable ensure equal block count, total width, and square sum. The root at 3 gives s*=log₂3 with the exact multiplicity m, and both lists contain multiple distinct widths, so curvature is strictly positive. For odd m≥3 there is precisely one strict reliability reversal when D>D*, by the [variation transfer argument](https://github.com/eliottcassidy2000/math/commit/5830023015f832e34f0bebd25a0a387598c57805), whose two optimizer inequalities work for this same dual form at any D>1. For D below D* there is none. This concerns the local spectral model only.
