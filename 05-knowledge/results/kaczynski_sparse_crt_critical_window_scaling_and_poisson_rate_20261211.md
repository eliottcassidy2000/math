# Sparse CRT: exact finite-depth scaling across the leaf transition

Extend [Gauss's quantitative critical-window bound](gauss_sparse_crt_matching_critical_window_certificate_rates_20261211.md) and the [supercritical sandwich](kaczynski_sparse_crt_supercritical_sandwich_and_certificate_rate_20261211.md). In the two monotone tree-message iterations f_R,g_R started at 0 and 1, if R log(c/e)→β for any fixed real β, then

    √R (g_R−f_R) → (2/e) √[6β/(1−exp(−β))].              (1)

At β=0 use the continuous value √6 inside the factor 2/e. The convergence is uniform on compact β-windows in the sense of replacing the limiting β by R log(c/e). In G(n,n,c_n/n) choose R=floor(a log n) for sufficiently small fixed a. If R log(c_n/e)→β, the probability that any square is left unresolved by this depth is asymptotic to

    (2/√R) √[6β/(1−exp(−β))].                             (2)

In this window the actual savings ν−b also satisfy a total-variation bound O(1/√log n) to the Poisson law of intensity c_n^4 u(c_n)^4/4, where u=e^(−cu). The coefficient in (2) is a certificate-failure constant, not a claimed leading coefficient in the total-variation bound.

## Inverse-square clock

Center at u(c), put k=c u and t=c(x−u). Then log(c/e)=log k+k−1 and a one-step iteration is t↦k(exp(−t)−1). Its two-step iterate G preserves signs and satisfies

    G(t)=k²t+[k²(k−1)/2]t²+[k²(1−3k+k²)/6]t³+O(t⁴).

Let β_R=R log(c/e), so k²=1+β_R/R+O(R^(-2)). After a sufficiently large fixed burn-in the two extremal starts are in any fixed small neighborhood of zero, uniformly in the compact window, by continuity of finite iteration and convergence at c=e. The two extreme brackets are monotone, so both stay there. No extremal iterate equals zero, because each map is strictly one-to-one and u is interior. For two-step counters j put Z_j=t_j^(-2). Expansion gives

    Z_(j+1)=(1−2β_R/R+O(R^(-2))) Z_j + 1/3
             + O(|t_j| + R^(-1)√Z_j + R^(-1)).

For clarity, factor t from G(t); the linear-in-t perturbation is O(t/R), the cubic gives −t²/6 in that factor, and the remainder is O(t³). Inverse squaring proves the recurrence. The inequality √Z≤1+Z and discrete summation first give Z_j≤C R for j≤R/2 after fixed burn-in. The accumulated error is o(R), since R^(-1)√Z_j≪R^(-1/2) and the mean of |t_j| tends to zero (choose a fixed burn-in bringing the monotone endpoints as close to zero as desired). By geometric summation, at j=R/2+O(1),

    Z_j/R = (1−exp(−β_R))/(6β_R)+o(1).

Both signs have the same leading magnitude. One more application of the single map exchanges signs while keeping the magnitude to first order. Dividing their separation by c→e proves (1).

## From one square to all squares

For a specified square conditioned present, its four outward depth-R neighborhoods couple to independent Poisson(c_n) trees with polynomially small error by the growing-depth exploration in Gauss's note. This remains true with r≤log log n disjoint specified squares, with an error O(n^(−δ)) for some δ>0: the comparison forest has O(r c_n^R) expected vertices; stop at n^(1/4) and choose a small so the expectation is below n^(1/8); below the cap usual neighbor draws and repeated labels cost O(n^(-1/2)) total. This coupling includes the no-collision check for these trees. For fixed one square the unresolved probability is g_R⁴−f_R⁴+O(n^(−δ)), which by (1) is asymptotic to 8e^(-4)√[6β/(1−exp(−β))]/√R. Multiply by expected square count c_n⁴/4+o(1). For ordered pairs the disjoint-tree approximation gives a second factorial moment O(1/R)+O(n^(-δ)); overlapping pairs cost O(1/n). Bonferroni proves (2). Summing the one- and two-square exploration errors makes failure of the *global* disjoint-tree condition polynomially small; the same holds for nonstar bicliques larger than squares.

Here are details upgrading the certified count to total variation, rather than only qualitative Poisson convergence. Let X_R count squares with four certified F-roots, requiring individual tree exposure valid, and set θ_R=(c_n⁴/4) f_R⁴. For all r≤J=floor(log log n), the r-th factorial moment differs from θ_R^r by O(C^r n^(−δ')) for fixed C,δ'>0. Disjoint square tuples give this by joint exploration and the O(r²/n) relative count correction. For intersecting tuples, identify labeled vertices within 4r formal slots: the number of patterns is at most (4r)^(4r)=n^o(1). One connected part has at least two distinct cycles, hence at least one unit of edge excess; the others have nonnegative excess. The overall contribution is O(n^(−1+o(1))). This justifies the uniform moment estimate including overlap.

For 0≤j≤J/2, inclusion-exclusion for exactly j counts (multiply the binomial expansion of (1−1)^(X_R−j) by binom(X_R,j)) brackets the point probability using moments up to order J and next-term error O(C^J/[j!(J−j)!])+O(n^(−δ'/2)). Use matching brackets for Poisson(θ_R) and sum over j≤J/2. For larger j use the factorial moment at floor(J/2) to get the same super-polylogarithmic tail. Thus TV to Poisson(θ_R) is o((log n)^(-B)) for every fixed B. Equation (2) and the polynomial probability of faulty global geometry couple X_R to actual savings with failure O(R^(-1/2)). The parameter θ_R differs from c_n^4 u(c_n)^4/4 by O(R^(-1/2)), by the same reciprocal-clock calculation. Poisson parameters are Lipschitz in total variation by an independent increment coupling. This gives the stated actual law bound and does not decide which ambiguous square saves.

## Three fresh archive lenses

* [THM-485's two hard-core temperatures](../../01-canon/theorems/THM-485-two-temperatures-viswanath.md): a small parameter change can live on a different clock from the actual recursion. Here the dimensionless temperature is R log(c/e).
* [CPQ mirror folds](cpq_defect_family_mirror_folds_20261104.md): keep the two opposite branches rather than deducing them from an unmarked average. Their leading reciprocal clocks agree despite opposite signs.
* [Three reciprocal clock windows](riemann_three_reciprocal_clock_windows_np_20261210.md): retain the reciprocal coordinate to make alignment algebraic. Here inverse square linearizes the parabolic drift at the required accuracy.
