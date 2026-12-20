# Critical CRT log residuals are a summable perturbation of independent exponentials

The [Beta(3,1) residual law](https://github.com/eliottcassidy2000/math/blob/5955d3aeea9e622623728aa06d7f84a3eac18d11/research/euler-gilbreath-crt-critical-residual-beta-law.md) gives uniform conditional CDF errors of order (log t)^2/t on the critical-gauge subtree, where t=log(1/s). This already implies a stronger statement than fixed-window asymptotic independence. On a single probability space, the normalized logarithmic residuals can be coupled to independent exponential variables of rate 3 so that the absolute sum of the errors is finite almost surely.

Write U_n=(s_n−x_n)/(C s_n^(4/3)). Along all branches t_n grows at least geometrically once the root is small, so the conditional law F_n of U_n differs from u^3 by at most ε_n≤Aη^n, for some η<1 uniformly. Generate U_n by the generalized quantile F_n^(-1)(V_n), using independent uniforms V_n; this constructs exactly the same law on marked prime branches, including all atoms. Let E_n=−(1/3)log V_n, independent Exp(rate 3) variables. The CDF inequalities imply

    max(0,V_n−ε_n) ≤ U_n³ ≤ min(1,V_n+ε_n)

even for atomic F_n, by using the left and right CDF limits at the quantile. By Borel–Cantelli, almost surely V_n≥√ε_n eventually. The logarithmic difference then obeys

    |−log U_n−E_n| ≤ const·√ε_n.

Finitely many earlier differences are almost surely finite since the chosen subtree keeps U_n>0. Summing proves the coupling. No rate in total variation to a continuous law was assumed or used.

In particular

    (Σ_(j<n) (−log U_j) − n/3)/(√n/3)

converges in law to a standard normal, and the centered sums have almost-sure limsup and liminf ±1 after division by (1/3)√(2n log log n). These follow directly from the independent exponential central limit theorem and law of the iterated logarithm, since the cumulative coupling error stays bounded. The sums also have an exact interpretation in terms of scale growth: if t_j=log(1/s_j), then −log U_j=t_(j+1)−(4/3)t_j+log C. Thus the fluctuation observable is the sum of scale increments after removing the deterministic (4/3)-stretch and centering.

This describes the particular measure constructed by distributing critical Hausdorff-gauge budgets over the feasible tree. It does not describe arbitrary branches, optimizer tails, or spacings of consecutive primes.
