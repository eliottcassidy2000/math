# Sharp deadline compression and a faster exact menu search

This extends the [exact nested deadline channel](https://github.com/eliottcassidy2000/math/blob/f48106ec5861f9bed4f9d021f913ac087872061c/research/gilbreath-deadline-channel-exact-capacity-and-jacobi-spectrum.md) and [its sparse menus](https://github.com/eliottcassidy2000/math/blob/e73337bf26ef264e99e4cd217b6c895ae9abd841/research/gilbreath-deadline-capacity-sparse-menu.md). Assume the common suffix law and the positive masses q_1 < ... < q_m are given, and use natural logarithms. The maximum menu loss under the sparse construction's no-omission-beyond-log-width δ condition is at most **δ²/24** nats, not δ²/8. The quadratic constant 1/24 is best uniformly. The menu dynamic program also admits **O(k m log m)** arithmetic/comparisons, down from O(k m²).

## Exact edge deficit and the sharp constant

The edge from zero to the first positive mass has weight one. Between positive masses a,b the weight, with t=log(b/a), is the scale-free function

    h(t) = (1−exp(−t)) exp(−t/(exp(t)−1)),  h(0)=0.

The sum for any refinement of this edge is at most t/e by Jensen: average the derivative 1+log(q) on each subinterval, apply convexity of exp(−s), and sum the resulting integrals of 1/(e q). The upper bound is approached by mesh tending to zero. The exact logarithmic worst edge loss is therefore

    D(t)=log(t/(e h(t)))
        = log(x/sinh x)+x coth x−1,   x=t/2.

Here D′(t)=1/t−t/(4 sinh²(t/2))≥0. In fact D′(t)≤t/12: equivalently 1/sinh² x ≥ 1/x²−1/3. This is automatic for x≥√3. For 0<x<√3, write sinh² x=∑_(n≥1)c_n x^(2n), c_n=2^(2n−1)/(2n)!. Each c_n/c_(n−1)≤1/3 for n≥2, so (1−x²/3)sinh² x≤x². Integrate from zero to get D(t)≤t²/24, and Taylor expansion gives D(t)=t²/24+O(t⁴).

Keep the earliest and latest masses. For any coarse edge containing omitted masses, suppose its log length is at most δ. Each refined edge total is then at most exp(D(δ)) times its coarse weight, and unchanged edges have ratio one. Summing and taking logs proves the capacity bound D(δ)≤δ²/24 for the sparse menu. The inherited first-and-last-in-bin rule meets this condition even when a coarse edge crosses several empty bins, since those edges contain no omitted mass. Sharpness uniformly over models: choose arbitrarily many coarse log-gaps of length δ, densely refine each, and let their count tend to infinity so the fixed first-edge weight one is negligible. The total loss tends to D(δ); then send δ to zero. This does not claim every menu or finite tape attains the bound.

## Strict concavity selects equal log gaps and makes the DP monotone

h′/h=t/(4 sinh²(t/2))>0. The sign of h″ is negative precisely when

    2x sinh x cosh x − sinh² x − x² > 0,  x=t/2.

That difference vanishes at zero and has derivative 4x sinh² x>0. Thus h is strictly concave. On the continuum of allowable masses between fixed q_1,q_m, the unique maximum for k≥2 anchored deadlines is their geometric progression, by Jensen at fixed sum of log-gaps L=log(q_m/q_1). The optimum is exactly

    log(1+(k−1)h(L/(k−1))).

Its loss against the unrestricted continuum capacity log(1+L/e), at fixed L>0 and large k, is L³/[24(e+L)(k−1)²]+O_L((k−1)^−4). This continuum optimizer does not assume the corresponding masses occur in a given discrete menu.

In the discrete case, x_i=log q_i. For two predecessor positions a<a′ and endpoints b<b′ with a′<b, concavity gives

    h(x_b−x_a)+h(x_b′−x_a′) ≥ h(x_b′−x_a)+h(x_b−x_a′).

This follows by comparing the same increment x_a′−x_a at the two translated arguments. Predecessor zero has constant weight one, so its corresponding inequality follows from h increasing. Adding each predecessor's old dynamic-program value does not change the inequality. Consequently the **smallest** maximizing feasible predecessor is nondecreasing as the endpoint moves right: a crossing would allow swapping the two choices, and equality would contradict taking the smaller predecessor at the earlier endpoint. The feasibility triangle causes no exception because both crossed choices are feasible at both endpoints. For each stage solve the midpoint endpoint by scanning its currently allowed predecessors, then recurse left with its argmax as the upper bound and right with it as the lower bound. Each level visits O(m) total predecessor slots, counting the shared endpoint at splits; depth O(log m). Store argmaxes to recover the menu. If an anchor is mandated, split at anchor positions and apply the same monotonic search within each allowed endpoint block. No finite-precision tie claim is needed in the proof. A seeded floating-point smoke test with 600 random monotone grids compared 6,816 stages and 233,747 endpoints to exhaustive predecessor scans; it is a check rather than a certificate of exact transcendental comparisons.

## Cross-archive interpretation

- [Spectral-simplex audit](https://github.com/eliottcassidy2000/math/blob/cfaf5f7f1612ce8d3755df5266a8f3a55f06f195/01-canon/theorems/THM-134-schur-concavity-dichotomy.md): a flat allocation wins only after a concavity test on the correct coordinates. For this model the proven strictly concave variables are log-gaps, not ordinary mass gaps.
- [Signed endpoint cocycle](https://github.com/eliottcassidy2000/math/blob/cfaf5f7f1612ce8d3755df5266a8f3a55f06f195/01-canon/theorems/THM-2162-signed-endpoint-cocycle-and-bv-component-split.md): gaps not containing lost marks contribute no change here; a separate endpoint effect survives as the exact first-edge weight. This is an analogy between error localizations, not a transfer of its signed discrepancy law.
- [Level-five Keller audit](https://github.com/eliottcassidy2000/math/blob/cfaf5f7f1612ce8d3755df5266a8f3a55f06f195/01-canon/theorems/THM-3525-level-five-degree243-separability-and-discriminant-square-class.md): dropping one interpolation node can fail exact recovery. Here a small capacity defect neither preserves a named prior nor the full rank. This is a contrast about the observable, not a common arithmetic construction.

**Scope.** This improves information compression and menu selection for a supplied common suffix law. It does not compute that law for actual prime heights, transfer the independent-mark threshold to those heights, or prove Gilbreath.
