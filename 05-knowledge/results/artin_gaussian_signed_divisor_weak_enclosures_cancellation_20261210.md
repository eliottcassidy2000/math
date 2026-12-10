# Signed Gaussian divisor charts: what survives local cancellation

The [signed Artin and Dedekind Gaussian charts](artin_dedekind_gaussian_signed_divisor_charts_finite_failure_20261210.md) count the actual signed divisor, not the numerator and denominator in a chosen Brauer presentation. In that setting one can certify finite-precision **continuous local divisor readings** without assuming pole-zero separation. Exact hard-boundary counts need a different argument: close opposite orders can straddle a boundary and evade every finite fit.

Fix one positive-score Gaussian chart of the [finite-enclosure construction](dirichlet_gaussian_zero_atlas_certified_finite_enclosures_20261210.md), with node \(\lambda(\rho)\), known per-order amplitude \(a(\rho)=-J(2-\rho)\), and effective token and remainder bounds \(M,B_0\). A signed token \((\rho,\epsilon)\) carries amplitude \(\epsilon a(\rho)\), \(\epsilon\in\{-1,1\}\). Use at most \(M\) tokens and fit the initial arithmetic samples to within a rational \(B>B_0\), with the same compact parameter domain including score zero. A signed integer order is represented by net multiplicity after opposite tokens at the same point are canceled.

Let \(\phi\) be any computable continuous real function on the chart which is zero in a neighborhood of the score-zero boundary. For instance use rational piecewise-linear tents inside a rational rectangle. Then for any specified tolerance one can **terminate with a certified numerical interval** of that width for
\[
 L_\phi=\sum_\rho \operatorname{ord}_\rho(L)\phi(\rho).
\]
This assertion uses effective uniform interval enclosures for the chosen \(\phi\); a slope bound for the piecewise-linear examples suffices. It is unconditional within the signed explicit-formula setting of the chart.

## Finite fitting determines continuous tests of the net divisor

The finite union of signed token configuration spaces is compact. Feasible sets for increasingly long sample prefixes are closed, nested, and contain the true positive-score divisor configuration. For any configuration surviving all prefixes, subtract its fit from the true modes. The bounded difference cannot contain a nonzero growing exponential mode. Half-step nonaliasing and \(a(\rho)\ne0\) then imply that the net order is the true one at every positive-score point. Distinct canceled pairs may remain as tokens but contribute exactly zero to \(L_\phi\). The possible score-zero modes also contribute zero by hypothesis.

The function \(Z\mapsto\sum_{(\rho,\epsilon)\in Z}\epsilon\phi(\rho)\) is continuous on the compact signed configuration space and is equal to \(L_\phi\) on the infinite feasible intersection. The range of its possible values over the finite feasible sets must therefore converge to that singleton. To certify a desired width, enumerate rational target intervals of that width and cover the closed bad configuration space outside an interval by interval-arithmetic cells. For the right interval, nested compactness gives a finite prefix eliminating every bad point; on the bad compact set some tested residual exceeds \(B\) by a uniform positive gap. Finer rational cells and more accurate arithmetic samples certify that gap. This is the stopping argument, with no assumption of a pole-zero separation distance.

In particular, if a true pole is visible, choose a nonnegative tent supported in a sufficiently small neighborhood containing that point and no other member of the net divisor. Its \(L_\phi\) is strictly negative. Enumerating such rational tents and increasing precision gives a finite localized witness. This route does not need to estimate all individual signed orders before flagging the pole.

## Why hard counting across a boundary is different

As a statement about the abstract signed fit model, exact counts to one side of a geometric boundary are not a continuous readout. Let the true fit have strict remainder slack and leave two token slots spare. At an interior positive-score point on the boundary of a rectangle, add a positive token just inside and a negative token just outside. For every fixed finite prefix the new contributions tend uniformly to zero as the pair approaches its common boundary point, because the finite amplitude and mode functions are continuous. Thus such pairs can keep passing the given finite tests while changing the rectangle's net integer count by one. This construction concerns feasible signed configurations, not an assertion that there are genuine \(L\)-functions realizing those perturbations.

In contrast, their contribution to every continuous test tends to zero. The safe certified output is the net divisor against continuous local probes, or explicit directional witnesses such as a negative bump. Recovering exact signed counts across chosen boundaries would additionally require a mechanism that excludes unresolved opposite orders near those boundaries; mere compactness, which suffices for unsigned zero counts, does not do that here.
