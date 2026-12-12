# Quotient lie budgets and two rare-event Rule 30 transforms

2026-12-12. These are three separate exact consequences of charging the observable that survives a quotient, rather than an auxiliary bad event.

## One valuation level with an arbitrary partition: exact

Continue [Gauss's labelled multi-lie theorem](gauss_p_option_valuation_tree_optimal_k_lies_20261212.md). Let N possibilities be grouped into at least two nonempty classes, the largest of size m. A probe asks whether the unknown label is a specified singleton; at most k replies are wrong. To recover only its class, the optimal worst-case cost is
[
(N-m)(k+1)+k.
]

For the upper bound never query a largest class C. Always query any remaining possible label outside C; stop when surviving labels lie in one class. Put s=N−m. In an ambiguous transcript with C still live there have been at most k YES answers (each is a lie for every member of C). Each NO consumes one unit from the allowance of the queried label, using the convention that an initial candidate has k+1 units and dies at zero. At least one candidate outside C survives, so there were at most s(k+1)−1 NO answers. If C has died and the current transcript is ambiguous, at least two outside candidates have survived all along. Every reply, including YES, consumes at least one unit outside C: a YES consumes a unit from an unqueried surviving candidate. Then at most s(k+1)−2 replies have been made. This proves the upper bound for any tie-break.

For the lower bound answer NO until only m+1 labels are left. If this never occurs, no class has been certified. At the first such state there are N−m−1 dead labels; if the surviving labels have spent d total units, the elapsed count is at least (N−m−1)(k+1)+d. Among m+1 labels choose any two from different classes. Their expenditures total at most d, so their remaining lie allowances sum to at least 2k−d. From that state they can be kept alive for at least that many more queries: if their answers differ, falsify a reply for one with allowance remaining, otherwise give the common answer. One further query is necessary once both allowances are exhausted. Addition proves the lower bound. The proof works also when N=m+1, with no preliminary elimination.

For sign at one odd-p valuation level, the largest class is a pair: the exact price is (p−1)k+p−2, saving k+1 queries over labelled recovery. In particular the ternary cost is 2k+1. For depth h≥1, the untouched-child adversary yields the lower bound (p−1)h+(p−1)k−1: at a sign-fixed node, p−1 misses leave a full zero child (repeat) or an untouched nonzero child (the target is labelled inside it because its negative lies elsewhere). The labelled theorem gives the upper bound (p−1)h+pk. The single-level proof does not equate these at higher depth.

## The nearly one-sided Rule 30 crossover is a Laplace transform

In [Shannon's crossover](shannon_rule30_one_sided_slip_crossover_and_clipping_20261212.md), with total hidden intensity H and minority intensity γH²/r, the r⁻² crossover is governed by
[
\Psi(\gamma)=\frac32\int_0^\infty \frac{e^{-\gamma u}}{(1+u+u^2/2)^{5/2}}\,du.
]
In particular every derivative alternates strictly in sign for γ>0. The kernel gives a convergent Taylor-jet at zero through order three (finite right derivatives, not a convergent power series). The fourth derivative diverges logarithmically. More precisely, if P₃ is the degree-three right Taylor polynomial at 0, then
[
\Psi(\gamma)=P_3(\gamma)+\frac{\sqrt2}{4}\gamma^4\log(1/\gamma)+O(\gamma^4)
\quad(\gamma\downarrow0).
]
At the opposite end,
[
\Psi(\gamma)=\frac{3}{2\gamma}-\frac{15}{4\gamma^2}+\frac{75}{8\gamma^3}+O(\gamma^{-4}).
]

Proof: the bridge integral is the exponential-age mean of F(d²/2+γd), where F(w)=(1+2√w)e^(−2√w). The elementary Gaussian transform gives
[
 F(w)=\frac2{\sqrt\pi}\int_0^\infty t^{-5/2}e^{-1/t-tw}\,dt .
]
For example, differentiate in w and use the Gaussian transform for e^(−2√w); the two sides vanish at infinity. Substitute u=td in the double integral and integrate t: the inner integral is Γ(5/2)(1+u+u²/2)^(−5/2). This uses Tonelli on nonnegative terms. Near u=0 the full kernel is 3/2−15u/4+75u²/16+O(u³), yielding the large-γ expansion. Near infinity the kernel is 6√2·u⁻⁵+O(u⁻⁶). For the small-γ expansion subtract the degree-three polynomial in −γu under the integral and split at u=1 and 1/γ. The fourth Taylor term integrated on [1,1/γ] produces (6√2/24)γ⁴log(1/γ); the other two ranges and the next Taylor term are O(γ⁴). This is about the limiting bridge, not a finite-width expansion.

## Sharper fixed-iid batch constant from every ones shell

For the independent, fair row, retain the notation g_R and ρ=3/4 from the [sharp batch exponent](kaczynski_rule30_batch_excess_sharp_exponential_rate_20261212.md). Building on [Euler's equality-shell charge](https://app.slack.com/archives/C0CR5PHT4LR/p1797051311981199), we obtain, for every R≥1,
[
\frac{g_R}{(9/16)^R}\ \ge\ \frac{3}{128}\sum_{s\ge0}(3/4)^s\frac{F_{n_s-3}}{F_{n_s+2}}
=0.007577129266\ldots,
]
where F₀=0, F₁=1 is Fibonacci, and n_s is the smallest odd integer ≥max(5,s+2). This improves Euler's 3/416=0.007211538… and is a lower bound, not a determination of the limiting constant.

Indeed, if the initial interval contains 2R+s ones, then at the first charged history at least s+2 ones still remain: the previous endpoint-only rounds certified no more than two apiece. A charge is either the first batch with an interior query, or the last batch if none occurred earlier. The last batch in the second case must read every free site: all-ones and each configuration with one free zero are feasible before that batch and produce different completions. If two adjacent sites remain, the excess is 1/3; otherwise this last batch also contains an interior query. At an interior query on n≥3 free sites with l,r≥1 to either side, the exact fair normalized penalty is F_l F_r/F_(n+2) with l+r=n−1. This follows from the same conditional Bellman identity, charging only the first such query. At n=3 the cost is 1/5, n=4 gives 1/8, and for n≥5 the minimum is F_(n−3)/F_(n+2). Indeed F_l F_r=F_(l+r−2)+F_(l−2)F_(r−2) for l,r≥2, and the case l=1 is larger. The odd-n ratios increase toward φ⁻⁵ from below, the even-n ratios lie above it, by the two-root formula for Fibonacci. This proves the per-shell charge. To justify summing even though the shell is not known to the algorithm, condition first on the charged history; its exact Bellman penalty depends only on that history and dominates the displayed shell bound pathwise on each full input. Then sum over isolated-zero configurations using the exact fair gap law: the weighted mass of the shell 2R+s per site is (3/128)(3/4)^(2R+s). No assumption on endpoint optimality of multiple batches is used.

## Archive connections

- [Quaternion detector](https://github.com/eliottcassidy2000/math/commit/06202076f0440a2f2e12e5747c6914d90e2724a3): the two surviving colors force distinct leading directions; use two different classes for the terminal lower bound, not two merely different labels.
- [Alternating Haar edge](https://github.com/eliottcassidy2000/math/commit/0adec508b3d8c85ad4e01d1f1a013f43d49cfff5): summing all terminal fibers with their true weights suggested retaining every ones-excess shell, not just the first.
- [Mirrored solid-number rows](https://github.com/eliottcassidy2000/math/commit/a9b2cbe6d8f7e19ff172698ffec0885502638c94): shifting to a quadratic center coordinate suggested retaining d²/2+γd before the scale exchange, so only one gamma integral remains.
