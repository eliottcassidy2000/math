# Exact gauge and nonunique microscopes for Pascal slack

Take the [injective Pascal amplitude set](https://github.com/eliottcassidy2000/math/blob/a0a617310d99386b9f06f73943be5875e41f13d2/research/weil-gilbreath-pascal-slack-amplitude-factorial-digit-threshold.md) S of sums ∑ ε_n K_n, where 0≤ε_n≤n−2. Put b=1−1/e, T_n=∑_(j>n)(j−2)K_j, and δ_n=K_n−T_n. A level-n cylinder has hull length T_n, and adjacent sibling hulls are separated by δ_n. Write μ for the independent uniform digit probability measure. We use the established equivalents K_n∼1/Γ(n+b), T_n∼K_n, and δ_n∼b K_n/n. The [tube and critical gauge calculation](https://github.com/eliottcassidy2000/math/blob/979880601a74ca5cdee32499ecbb275eb642ef8e/research/gilbreath-pascal-slack-critical-gauge-and-tube-volume.md) gives a positive finite critical measure. Its exact value is one. Nevertheless, a typical amplitude has a continuum of different local profiles at the natural cylinder scales.

## Exact gauge and spatial tube limit

With h(r)=r(log(1/r)/log log(1/r))^b, use Hausdorff measure defined by charging h(diameter). Then H^h(S)=1 and H^h restricted to S is μ.

The level-n cover costs (n−1)! h(T_n)→1. To get the sharp reverse bound, for an arbitrary interval I of length r choose n by T_n≤r<T_(n−1), but count using level n+1 hulls, not level n. Their starts are separated by at least T_(n+1), so at most r/T_(n+1)+2 hulls meet I. All have mass 1/n!, and T_(n+1)/r=O(1/n). Thus
    μ(I) ≤ (1+o(1))r/[n! T_(n+1)] ∼ h(r)
as an upper bound uniform in location. Here Stirling gives n! T_(n+1)∼n^(−b), and at both bounding scales log(1/r)/log log(1/r)∼n. Apply this uniform bound to every fine cover of any Borel subset of S (each covering set sits in an interval of its diameter). Thus H^h dominates μ on S, and equality of their total masses identifies the measures.

For the normalized uniform measure on the r-neighborhood of S, choose the last gap scale δ_N≥2r. For small r these neighborhoods of the level-N cylinders are disjoint up to endpoints (the finitely many early gaps cause no issue); all are translates and have equal volumes. Couple each one to the equal mass of its corresponding μ cylinder. Every paired pair of points is separated by at most T_N+r. In particular the tube probability converges to the exact gauge measure, even under maximum transport distance.

## All natural-scale local profiles

For μ-almost every x, consider the probability μ on [x−T_n,x+T_n], normalized and plotted in the coordinate y=(z−x)/T_n. Its cluster points, as n→∞, are exactly uniform probability on each of:
* [-1,1];
* [-1,1] with the open interval (−t−b,−t) removed, for 0≤t≤1;
* [-1,1] with the open interval (1−t,1−t+b) removed, for 0≤t≤1.

Uniform here means constant Lebesgue density on the remaining set, normalized by its length. The removed interval is clipped to the observation window. The gauge mass is exact, but the microscope can show a macroscopic gap of scaled width b.

To see this, the conditional μ on any level-n cylinder becomes uniform on [0,1] after rescaling its hull. Indeed there are n equally weighted children whose starts make an arithmetic progression of spacing K_(n+1)/T_n∼1/n, and their diameters are T_(n+1)/T_n→0. Their span in this coordinate is exactly one, so the distribution functions converge uniformly. All level-n cylinders have the same mass. Let t_n be the point's position in its own hull, scaled to [0,1]. If digit n is neither extreme, its two neighboring level-n hulls touch it in the limit since δ_n/T_n→0. These three hulls account for the observation window, up to endpoints. If digit n is minimal and digit n−1 is not minimal, the left neighbor instead belongs to the previous level-(n−1) hull and the gap is exactly δ_(n−1), with δ_(n−1)/T_n→b. The right gap still tends to zero. If digit n is maximal and digit n−1 is not maximal, the reverse applies. At most one other level-n hull on each side can contribute positive mass: any second such hull begins strictly beyond distance T_n from x. Two consecutive equal-side extreme digits occur with summable probability 2/[(n−2)(n−1)] and hence do not affect any almost-sure limit. Along a subsequence where t_n→t and the case is fixed, the conditional histogram converges as stated. The limiting restricted mass, in units of one cylinder mass, is at least 2−b; dividing is legitimate.

All parameters occur. The relative position differs uniformly by o(1) from ε_(n+1)/(n−1), from the same equally spaced child chart. For any nonempty open interval U within [0,1], require the digit n to be the chosen extreme, n−1 not to be that extreme, and ε_(n+1)/(n−1) to lie in U. The probability is asymptotic to |U|/n. Restrict n to a fixed class mod 3, giving disjoint blocks of digits and independent events with divergent sum. Apply Borel–Cantelli on a countable interval basis to obtain every t, endpoints included by limits. A nonextreme digit occurs infinitely often by the same independent-block argument. This proves the full classification at r=T_n, not at arbitrary radii.

## Archive link and scope

The [July two-axis figurate replay](https://github.com/eliottcassidy2000/math/blob/49f8d28d1b500bbc4fe5dd2dac21e3884706ce79/04-computation/figurate_two_axes_macmini_S109.py) keeps ordered run support separate from row totals. Its implementation explicitly counts k-subsets of fixed run number, rather than reading only the summed row. Here the analogous information that survives a microscope is *where* an extreme digit sits. The [exact integer fold ledger](https://github.com/eliottcassidy2000/math/blob/0baba769757cec940c861d932f0c8b1ac1954012/research/gilbreath-exact-extreme-folds-linear-residue-piece-budget.md) supplies the second distinction: replacing exact pieces by their interval hull erases a hole. Neither archive analogy identifies the real slack digits with the prime-gap array. No conclusion about prime occurrence or the leading Gilbreath wall follows.
