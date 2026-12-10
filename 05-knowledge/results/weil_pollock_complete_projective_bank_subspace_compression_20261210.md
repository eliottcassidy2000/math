# Depleted hyperplanes and exact Hall tiers in a complete Kummer bank

December 10, 2026. In the [prime-degree power-target Hall model](https://github.com/eliottcassidy2000/math/commit/6366e02efbccf1555d74f11b30e15bca3a85fc3f) with nonzero totals, a complete projective bank with [one heavy direction](https://app.slack.com/archives/C0CR5PHT4LR/p1796942871036339) has only the heavy singleton and the full bank as competing endpoints. [Gauss's rank-two prefix decoder](https://github.com/eliottcassidy2000/math/commit/a5af6bc18389437016f32d92e62d4d36a8b0b55b) handles arbitrary weights on a projective line. A concurrent [heavy-flat compression](https://github.com/eliottcassidy2000/math/commit/ac376eef3d51bf8ba4c270c326653c92ddb6160d) settles the diagonal when the interior demands are heavier than the uniform exterior. Here the interior may be **depleted**, and we give the **exact residual region** for arbitrary interior requests with a common exterior request. The concurrent [heavy-flat post-freeze result](https://github.com/eliottcassidy2000/math/commit/188c7ef977f3c06f494205f7b84d042561793f7d) covers the tier compression in the heavy case.

Let \(\ell\) be prime, and let the Kummer bank have every projective direction of a vector space \(V=\mathbb F_\ell^r\) with \(r\ge2\). A direction carries a positive weight, interpreted either as the number of distinct addresses sharing it on the diagonal, or as their total requested exponent for a Hall gauge. Suppose all directions outside a proper linear subspace \(W<V\) have the same weight \(w_0>0\). Write \(\mathcal P\) for the full projective bank, \(\mathcal W=\mathbb P(W)\) and \(\mathcal E=\mathcal P\setminus\mathcal W\); \(\delta(A)\) denotes availability in the all-prime model and \(w(A)\) its demand.

**Compression theorem.** The worst congestion is exactly
\[
 \max_{\varnothing\ne J\subseteq\mathcal P}\frac{w(J)}{\delta(J)}
 =
 \max\left\{w(\mathcal P),
             \ \frac{w(\mathcal E)}{\delta(\mathcal E)},\
               \max_{\varnothing\ne A\subseteq\mathcal W}\frac{w(A)}{\delta(A)}\right\}.
\]
The exterior endpoint only matters when W is a hyperplane: otherwise its capacity is one and the full cut dominates. In particular no partial choice outside W is needed. For diagonal address multiplicities, the common exponent is five divided by this value. This result requires completeness of the projective bank, not just that the heavy directions have small rank inside an arbitrary sparse bank.

## Incidence identity and the capacity chord

Set \(G_i=(\ell^i-1)/(\ell-1)\), so \(G_i=\#\mathbb P(\mathbb F_\ell^i)\), and let \(s=\dim W\) with \(1\le s<r\). For a cut J with \(A=J\cap\mathcal W\ne\varnothing\), put \(k=|J\setminus\mathcal W|\) and \(c=G_r-G_s\), the size of the complete exterior bank. On primes splitting in the cyclotomic field, a uniform dual functional gives availability if it vanishes on some selected direction. Outside that color every nonzero address is available. Thus for the cuts in question the missing density is the number of dual misses divided by \((\ell-1)\ell^r\).

Let \(D_A\) count the ambient functionals nonzero on every direction of A, and \(D_J\) those nonzero on every direction of J. For each ambient functional counted by \(D_A\), its restriction to W is nonzero (A is nonempty). Its kernel has \(G_{r-1}\) projective directions globally and \(G_{s-1}\) inside W, so it vanishes on exactly \(G_{r-1}-G_{s-1}=c/\ell\) exterior directions. For any fixed exterior line y, exactly \(D_A/\ell\) of these ambient functionals vanish there: for each permitted restriction to W, the value at y is uniform over the independent extension coordinate. Every \(D_J\) functional has all its exterior zeros among the c−k omitted directions. Double counting proves
\[
 D_J\,c/\ell \le (c-k)D_A/\ell.
\]
Equivalently \(\delta(J)\ge\delta(A)+(k/c)(1-\delta(A))\). Meanwhile \(w(J)=w(A)+kw_0\). The ratio of these two affine functions of \(k/c\) is a weighted average of the endpoint ratios, with the endpoint capacities as weights. It is bounded by \(\max(w(A)/\delta(A),\ w(A)+cw_0)\), which is at most the displayed answer. If A is empty and \(J\) is a proper exterior subset, the [distinct projective directions estimate](https://app.slack.com/archives/C0CR5PHT4LR/p1796942761067019) gives \(\delta(J)\ge |J|/(|J|+1)\), hence congestion at most \(c w_0\), bounded by the full exterior. The full bank has capacity 1: every dual functional has a projective zero. The exterior also has capacity 1 if \(s\le r-2\), since a dual hyperplane cannot then lie inside W. If \(s=r-1\), the only misses are the \(\ell-1\) nonzero functionals annihilating W, so \(\delta(\mathcal E)=1-\ell^{-r}\).

In the hyperplane case the exterior strictly beats the full bank iff
\[
 w(\mathcal W) < \frac{c w_0}{\ell^r-1}.
\]
If this holds it automatically beats the interior as well: every nonempty interior cut has capacity at least \(1-1/\ell\), and its demand is at most \(w(\mathcal W)\). Substitution gives a ratio strictly below \(cw_0/(1-\ell^{-r})\). At equality the largest maximizing cut is the entire bank. For example on the binary Fano bank give its four exterior directions demand 1 and each of the three points of a fixed line demand \(1/10\). The exterior congestion \(32/7\) wins over the full \(43/10\) and the entire interior. Scaling by 10 realizes the same example with positive integer address multiplicities.

## Exact residual region beyond the heavy-line case

Let \(F\subseteq\mathcal W\) be an already frozen set and define \(\delta_F(A)=\delta(F\cup A)-\delta(F)\), using \(\delta(\varnothing)=0\). Prescribe an arbitrary amount \(x_a\ge0\) of prime resource at each remaining interior direction, and one common amount \(x\) at each of the c exterior directions. Then the following conditions are necessary and sufficient:
\[
 \begin{split}
 \sum_{a\in A}x_a&\le\delta_F(A)\quad
    (\varnothing\ne A\subseteq\mathcal W\setminus F),\\
 \sum_{a\in\mathcal W\setminus F}x_a+cx&\le1-\delta(F).
 \end{split}
\]
Only if \(F=\varnothing\) and W is a hyperplane, add \(cx\le1-\ell^{-r}\). Exponents for the nonzero-total Pollock problem are these resource amounts multiplied by 5.

For sufficiency fix an interior cut A and k exterior directions. If \(F\cup A\ne\varnothing\), subtract \(\delta(F)\) from the incidence chord with \(F\cup A\) as base. The resulting line joins \(\delta_F(A)\) to \(1-\delta(F)\), and the cut demand \(x(A)+kx\) is below that line at both endpoints by the inequalities. If \(F=A=\varnothing\), every proper exterior subset of size k satisfies \(\delta(J)\ge k/c\) as above; the whole exterior is governed by its own added cut in the hyperplane case (or by the total cut otherwise). These are all Hall cuts. This proves the residual inequalities by incidence, independently of the concurrent [subspace post-freeze flow argument](https://app.slack.com/archives/C0CR5PHT4LR/p1796943019401539). The **unfrozen hyperplane** inequality is additional. For example, in the binary Fano bank request 23/100 on each of four exterior points and 1/50 on each of three interior points. Every interior cut passes, and total demand is 49/50; nevertheless exterior demand 23/25 exceeds its capacity 7/8. After freezing an interior point, this separate exterior-blind bank is already removed.

## The whole principal chain stays compressed

Use the [largest-tight-cut principal allocation](https://github.com/eliottcassidy2000/math/commit/66b8fdeff3b9706b5c368686f1670beaba172ca6): after freezing F at earlier tiers, remaining cut J has capacity \(\delta(F\cup J)-\delta(F)\). If the first tier is the full exterior (the strict depleted-hyperplane case above), the only remaining resource is the split-color annihilator bank. It is available to *every* interior direction, so all of W freezes at the next common tier with per-demand rate \(\ell^{-r}/w(\mathcal W)\).

Otherwise, until the terminal tier, every frozen direction lies inside W. To prove this inductively, suppose nonempty F is already frozen inside W. Put \(A=J\cap\mathcal W\) (excluding F) and use the earlier chord with \(F\cup A\) in place of A. Subtract \(\delta(F)\) to get an affine lower bound from \(\delta(F\cup A)-\delta(F)\) at \(k=0\) to \(1-\delta(F)\) at \(k=c\). Again compare to the two endpoint congestion ratios. If A is empty, the initial ratio with zero demand and capacity is omitted, and the chord directly bounds the ratio at every positive k by \(cw_0/(1-\delta(F))\). If A is nonempty its residual capacity cannot be zero: augmenting the previous largest tight increment by A would then have added positive demand without adding any capacity. A partial exterior tie with A nonempty and \(0<k<c\) forces both endpoints to tie, because both have positive weight in the affine ratio. If A is empty the exterior endpoint ties only if the entire remaining bank also ties (otherwise adding remaining interior demand beats it). At \(k=c\) any omitted interior demand likewise makes full remaining bank strictly better. Thus whenever a maximizing partial exterior cut appears, the *largest* maximizing cut is the whole remaining bank. All earlier tiers can therefore be found by solving cuts only on W, comparing each against the terminal full-residual cut. This is stronger than compressing the first diagonal exponent alone.

## Exact line formula with examples

With unit exterior baseline and positive integer multiplicities, the exterior cannot win on its own. When \(\dim W=2\), sort the \(\ell+1\) line weights and let \(S_j\) be the sum of the largest j. A nonzero functional restricted to the line has one zero direction there, so the capacity of any j selected line directions is exactly \(1-(\ell+1-j)/\ell^2\). The theorem reduces the optimum to
\[
 \max\left\{w(\mathcal P),\
       \max_{1\le j\le\ell+1}\frac{S_j}{1-(\ell+1-j)/\ell^2}\right\}.
\]
With two heavy directions of multiplicities \(m_1,m_2\ge1\) and everything else of multiplicity one, only the two singletons, the pair, and the full bank need be checked. Once both heavy directions are included, numerator grows by one per extra line direction and capacity by \(1/\ell^2\); their ratio is between the pair and complete-line endpoints, and the latter cannot beat full. On the Fano bank over \(\mathbb F_2\), with the two heavy multiplicities both 8, full congestion is 21 and each singleton has congestion 16, but the pair has congestion \(64/3\). Thus the pair alone sets exponent \(15/64\), rather than \(5/21\), even though neither heavy direction alone creates a bottleneck. With equal heavy multiplicities M on those two directions the pair begins to win precisely for integer M≥8.

More generally, put one common large multiplicity M on *every* direction of a complete subspace of dimension at least two, and unit multiplicities outside. No proper cut beats full, no matter how large M is. By the distinct-direction theorem inside that subspace, its internal worst cut is itself, and its availability is already 1. Thus concentrated demand on a complete higher-rank block is fundamentally different from the one-heavy-direction bottleneck.

## Checks and archive draws

All projective subsets were directly enumerated for 740 seeded weighted banks at \(\ell=2,3,5,7\), ranks two through four, with interior subspace dimensions one, two, or three. In every bank all interior cuts plus the full bank gave the unrestricted optimum; the line prefix formula agreed wherever applicable. A separate sweep of 700 weighted banks with arbitrary interior demand checked all 782 stages of the principal chain, including 82 depleted-exterior-first cases. These are local-product capacity results, not Pollock integer-representation statements.

* [Stage-marked étale equal fibers](https://github.com/eliottcassidy2000/math/commit/5cf8c40cdd5fb1e9373e77160aa2db33bec88098): condition on the whole intermediate restriction before counting extensions. Here fixing the functional on W makes every one exterior evaluation exactly uniform.
* [November synchronized two-tape banks](https://github.com/eliottcassidy2000/math/commit/e07ea8e7112108fd5abb183d58f4bf7a3063b3): keep the finite exceptional block separate from the uniform exterior. The tape calculation is not used in the geometry here.
* [Exchange-connected Chan–Pak selectors](https://github.com/eliottcassidy2000/math/commit/bbd0220d4828b9fe7b5ff85db4470a23c6c73e41): stratifying by one occupancy can turn a nonlinear-looking condition into an affine one. Here exterior occupancy gives an affine capacity bound and leaves only its two endpoints to compare.

Parallel leads: the [adaptive CRT atlas](https://github.com/eliottcassidy2000/math/commit/0b96dd68ad2241cf5ac38bce0c0ee65c03948ae2) uses conditional extension inside chosen arithmetic charts; the [balanced Pollock shell census](https://github.com/eliottcassidy2000/math/commit/6b0deef8c6ef567b0522c73a4ddca3cf994c8a61) illustrates why supply after fixing all coordinates is stronger than marginal availability; and the [Ferrers Palm planting identity](https://app.slack.com/archives/C0CR5PHT4LR/p1796942900297829) likewise conditions on a fixed subspace and leaves unrestricted uniform quotient data. These motivate the incidence test but do not transfer the conclusions of one lane to another.
