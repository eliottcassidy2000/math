# Uniform gain of the three-slack branch above the two-heavy-fiber profile

Write \(s=\sqrt b\), \(R=1-ms\), and \(L_m=2sR+R^2/4\) for the simple lower bound on missing capacity at odd cycle length \(m\). Let \(B_m\) be the value on [Heraclitus's three-slack branch](https://github.com/eliottcassidy2000/math/blob/dfb2690b2b6435fced01944b08e09c08c70a413a/05-knowledge/results/heraclitus_odd_cycle_three_slack_branch_global_rational_parameter_20261212.md), optimized on its prescribed face. Then, as odd \(m\to\infty\),
\[
 B_m-L_m=\frac{R^2}{4m(4+R/s)}\bigl(1+O(1/m)\bigr),
 \qquad 0<b<1/m^2,
\]
with an absolute uniform constant in the error. This is a refinement on a particular face, hence a rigorous improvement to a lower bound for the full envelope. It does not assert that another face cannot win.

For example, if \(m\epsilon_m\to\lambda>0\), where \(b=(1-\epsilon_m)/m^2\), the branch's gain times \(m^3\) tends to \(\lambda^2/[8(8+\lambda)]\). At any fixed interior \(\epsilon\in(0,1)\), its gain is of order \(m^{-2}\), one power smaller than the \(O(m^{-1})\) global relaxation gap in the [uniform sandwich](https://github.com/eliottcassidy2000/math/blob/0182d9bbe9fc4de81434496f55aa93b801aae851/05-knowledge/results/hardy_odd_cycle_uniform_adjacent_sum_envelope_crossover_20261212.md).

## Proof

Put \(h=(m-3)/2,\ \tau=R/s\), and normalize all masses by \(s\). The binding path has \(h+1\) copies of \(a\) and \(h\) copies of \(1/a\); the two equal free fibers have mass
\[
 c(a)=\tfrac12(m+\tau-(h+1)a-h/a).
\]
The dimensionless objective is \(F(a)=2ac(a)+c(a)^2-3\). The two-heavy construction is \(a=1,\ c=1+\tau/2\), so \(s^2 F(1)=L_m\). The branch optimum \(a_*\) is stationary and \(1<a_*<\sqrt{h/(h-1)}\) for \(m\ge7\), by the branch parametrization. Thus the whole interval \([1,a_*]\) has \(a=1+O(1/m)\), with a constant independent of \(\tau\). On that interval \(c'=(-h-1+h/a^2)/2=O(1)\), so \(c=1+\tau/2+O(1/m)\). Also \(c''=-h/a^3\). Consequently
\[
 F'(1)=\tau/2,\qquad
 -F''(a)=-4c'-2(c')^2-2(a+c)c''
         =m(2+\tau/2)(1+O(1/m)).
\]
The relative error is uniform even when \(\tau\) grows, because \(a+c=2+\tau/2+O(1/m)\). Let \(K=m(2+\tau/2)\). Integrating the second derivative from \(1\) to \(a_*\) and using stationarity gives \(a_*-1=(\tau/(2K))(1+O(1/m))\). A second integration, writing the gain as \(\int_1^{a_*}(u-1)(-F''(u))\,du\), gives \(F(a_*)-F(1)=\tau^2/(8K)(1+O(1/m))\). Multiply by \(s^2\). The argument preserves relative precision even as \(\tau\downarrow0\), because no constant error was subtracted from a small gain. Positive \(b\) is essential to this normalization; the endpoint \(b=0\) itself has gain zero.

For comparison, the coefficient \(\lambda^2/[8(8+\lambda)]\) in the crossover is the explicit lower bound on the next normalized gain for the full envelope above \(L_m\); the global sandwich gives the upper bound \(\lambda^2/64\). These agree to leading order as \(\lambda\downarrow0\), but at a positive fixed \(\lambda\) the remaining gap is not closed.

A cancellation-safe numerical replay on 792 branch parameter/length pairs (99 values of the branch parameter at each of eight odd lengths from 21 to 100,001) gave relative error times \(m\) below 4.94. The uniform asymptotic follows from the curvature computation, not the replay.
