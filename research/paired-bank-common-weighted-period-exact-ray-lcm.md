# All slope-two price clocks on a paired bank have one exact lcm

This extends [Cauchy’s shared price selectors](https://github.com/eliottcassidy2000/math/blob/417287e5d008b55992de2751d3aaeb00277d63bf/research/weighted-two-edit-shared-price-selectors-large-common-period.md) from a constructed menu to *every* paired swap bank and every price vector with entries at least 1 and fractional slope 2.

Let the connected components of the bipartite swap graph have shore counts (a_i,b_i), and d_i=a_i−b_i. Include both base shores and both reports for every swap. The common eventual period across all slope-two price vectors in {1,2} is exactly the lcm of
```
a_i                    for balanced components (d_i=0);
(a_i b_j−b_i a_j)/gcd(d_i,−d_j)   for d_i>0>d_j.
```
The same lcm covers arbitrary rational prices at least one whenever the fractional slope is two. This does **not** assert an equality to the unweighted optimal-cover counting quasiperiod for a general bank, or a common period for slopes other than two.

## Why a two-component menu reads the entire common clock

At weighted cost 2k every nonzero weight must be on a probe with price 1, and both shore masses are k. The paired swaps force equal weights along each connected component, so a single probe priced above 1 kills that component on the exact face. The surviving nonnegative component weights satisfy one balance equation Σd_i t_i=0. An extreme ray has either one balanced component or a pair of opposite charges. In the latter case the primitive weights are t_i=−d_j/g, t_j=d_i/g, with g=gcd(d_i,−d_j); their common shore total is exactly the listed determinant ratio.

For an admissible price vector some ray survives, since a fractional 2-cost optimum exists. By the [exact-level gcd theorem and its ray argument](https://github.com/eliottcassidy2000/math/blob/1e6cd784ce1fc90e3d4703f1334e588ecdd0909b/research/singleton-multicover-least-period-and-semigroup-realization.md), the least eventual period is the gcd of the positive integral exact levels; in particular it divides the level of every surviving primitive ray. The same argument applies to rational prices, since the scaled defect is discrete, and adding exact covers preserves it. Thus the displayed lcm serves every price vector. Conversely price only the components of one listed ray at 1 and charge 2 on one probe of every other component. The remaining exact cone is a single primitive ray, so the exact levels are precisely multiples of its listed level. Its least eventual cost period is that level. Repeating for each ray proves that the lcm cannot be decreased. This also gives a menu of at most quadratic size that witnesses the common period, without examining all price patterns.

## A global upper bound and a sharp one-hub case

The sum of all pair levels is at most Σ_(d_i>0) a_i · Σ_(d_j<0) b_j, since each pair level is at most a_i b_j. If there are P_0 probes in balanced components, the sum of their listed levels is P_0/2, while the product bound on nonbalanced components is at most (P−P_0)²/4. Together this is at most P²/4 for P≥2. The lcm is therefore at most [Landau's g(floor(P²/4))](https://arxiv.org/abs/0803.2160); its logarithm is at most (1/√2+o(1))P√log P. This is an upper bound, not the general sharp scale.

For [the single-imbalance hub](https://github.com/eliottcassidy2000/math/blob/edbc019cdc1589199609074e24fc80881bac28bb/research/unbalanced-single-hub-cover-quasiperiod-beats-landau.md), the listed levels are precisely ab+i. Thus the common **weighted cost** period equals the **unweighted counting** quasiperiod on this family, and its largest log has sharp order Θ(P^(2/3) log P). This transfers the determinant/private-prime construction to the weighted cost clock and improves the earlier lower order Ω((P log P)^(2/3)) for a fixed forest with many selectable prices. Both each individual period and the onset can remain polynomial while a shared clock is much larger.

For Cauchy’s 45-probe example the ray menu lists 13,17,19,23. Allowing any subset of the four peripherals does not introduce a new prime into the clock: every least period divides 96,577, and each of the four single selectors already forces its prime. This conclusion uses the exact face, not a fit to a transient.

Archive links: [CRT phase packets](https://github.com/eliottcassidy2000/math/commit/06c08eaeaa3ec4b4b80bd20cc4bb9775c342e29e) motivate a named selector per factor; [carry branch transport](https://github.com/eliottcassidy2000/math/commit/b252ba37bc16f52416733daca2d775c2668e31df) preserves the common hub with separate selectors; [clock versus cokernel](https://github.com/eliottcassidy2000/math/commit/eed957ff3c94dde33acc5c89646b84591598d1fc) warns that a period on one projection need not account for the joint marked clock. This is about repeatable tests, not a fixed cyclic phase bank.
