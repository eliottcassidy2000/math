# Seven-octahedral coverage: improved finite prefix and analytic tail

Let \(O(j)=(2j^3+j)/3\). The companion [eight-term theorem](../pollock_octahedral_universal_eight_20261209/README.md) proves that the universal budget is seven or eight. This note narrows the proven intervals for **seven**. The integer 17 still needs seven, so an improved finite prefix is not an improved lower bound on the number of slots.

| Seven-term result | Previous repo endpoint | New endpoint |
|:--|--:|--:|
| All positive integers through a finite inclusive endpoint | 342,499,598,694,773,137,886,464,506,906,135,049,177 | **360,581,836,066,702,056,247,793,268,876,687,146,305** |
| Every integer with \(\log N\) strictly above the cutoff, unconditional | 938570 | **936770** |
| Same, separately for \(N\equiv0,\pm1\bmod5\), unconditional | 892520 | **890420** |
| Same, using Dirichlet GRH | 531020 | **528320** |
| Same, using Dirichlet GRH, for \(N\equiv\pm2\bmod5\) | 525920 | **522770** |

The moving-prime rows use [the inherited abelian prime-in-window theorem](https://github.com/eliottcassidy2000/math/commit/a42b54a99). It needs Dirichlet GRH, not general automorphy, Artin holomorphy, or a GRH claim for arbitrary motives. The unconditional row does not use GRH.

## 1. FINITE-EXACT: extend the lower edge by 5.279%

Inherit the [two-trillion four-term seed](https://github.com/eliottcassidy2000/math/commit/22a7c60882) with its known small holes. In independent segmented bitset runs, a three-term block was made from sorted pair sums translated by the third octahedron. Translating these blocks by the 257 possible fourth terms \(O(0),\ldots,O(256)\) left no uncovered positions. Left overlap is \(O(256)\), and no right overlap is required. The two sets of output blocks were:

| Inclusive output interval | Block width | Number of blocks | Uncovered |
|---|---:|---:|---:|
| [2,000,000,000,000, 2,006,143,999,999] | 256,000,000 | 24 | 0 |
| [2,006,144,000,000, 2,030,719,999,999] | 512,000,000 | 48 | 0 |

An equivalent replay uses the [existing C++ verifier](../pollock_middle_axes_20261203/window_cover.cpp), from this directory:

~~~sh
g++ -std=c++20 -O3 -pthread ../pollock_middle_axes_20261203/window_cover.cpp -o /tmp/pollock-window
/tmp/pollock-window octa 2000000000000 2006143999999 256 256000000 8
/tmp/pollock-window octa 2006144000000 2030719999999 256 512000000 8
node check.js
~~~

For the exact lift, if \(k\) terms cover \([C+1,L]\), translate by each successive \(O(i)\) starting from \(O(0)=0\). These closed integer windows leave no gap as long as \(O(i)-O(i-1)=2i(i-1)+1\le L-C\). This makes \(L+O(i)\) the certified new endpoint with budget \(k+1\), where \(i\) is the largest index satisfying the inequality. The lower portions and hole ceilings for each budget come from the inherited finite certificate. The new rows are:

| \(k+1\) | Inherited \(C\) | Last anchor | Inclusive endpoint |
|---:|---:|---:|---:|
| 5 | 65,285,683 | 1,007,635 | 682,055,580,549,517,794 |
| 6 | 11,579 | 583,975,847 | 132,767,995,645,616,654,407,490,025 |
| 7 | 309 | 8,147,637,560,840 | 360,581,836,066,702,056,247,793,268,876,687,146,305 |

The core preserves an entire translated integer interval, not just the count of represented heights. A new activation at the far end adds a term; this argument cannot iterate indefinitely at fixed budget seven.

## 2. PROVED: use total bad-walk mass, not the worst initial state

Keep [Brady's quaternion reduction, especially Lemmas 8–10 and 17](https://arxiv.org/abs/1509.04316), the [rotation quotient](../pollock_five_adic_scale_branch_20261203/graph.js), and the [collision constants and smooth scale branches](../pollock_two_bound_nets_20261204/README.md). In a directed state \(s=(v,e)\), \(e\) is the prohibited first generator. The killed operator \(P\) averages over the five admissible steps, with a zero row at every good vertex and final vector \(\mathbf 1_{\rm bad}\). Let \(D=2^{49}\) be the integer scale, \(w_0=D\mathbf1_{\rm bad}\), and \(w_{k+1}=\lceil P w_k\rceil\) coordinatewise. The iteration is performed on rotation orbits but the sum must restore all full directed states with their multiplicities.

A reduced word of length \(n\) that fails from at least one vertex contributes at least one pair (word, failing vertex). Each such pair is counted five times if one also specifies an initial exclusion different from its first letter. Consequently
\[
 \#\{\text{nontourist words}\}\le 5^{n-1}\sum_s (P^n\mathbf1_{\rm bad})(s).
\]
Rounding gives \(P^{100}\mathbf1_{\rm bad}\le w_{100}/D\). The graph certificate gives \(w_{100}\le (q/D)w_{99}\), hence \(P w_{100}\le(q/D)P w_{99}\le (q/D)w_{100}\). With \(q/D<5^{-\gamma}\), for \(n\ge100\) use the new bound
\[
 5^{n-1-\gamma(n-100)} W/D,\qquad W=\sum_s w_{100}(s).
\]
As \(5^n<5M^{1/2+\tau}\), with \(M\) the quaternion norm and \(\tau=1/24000\), this is at most
\[
 \frac{W}{D}5^{99\gamma}M^{(1-\gamma)(1/2+\tau)}.
\]
The factor \(5^{99\gamma}\), rather than \(5^{100\gamma}\), uses the exact factor of five from initial exclusions. This replaces the previous uniform prefactor \(6VD/w_{\min}\). Keeping the full mass is important: just averaging over orbit representatives without their sizes is not the correct pair count.

| Form coefficients | \(q\) | \(W\) | \(10^7\gamma\) |
|---|---:|---:|---:|
| 29, 33, 49 | 562275976961159 | 241342687714256864256 | 7443 |
| 33, 37, 41 | 562242945414665 | 227914892973020779776 | 7808 |
| 19, 23, 31 | 561305660849314 | 38592739836160053600 | 18174 |
| 19, 23, 27 | 561471198144853 | 44738015310835044384 | 16342 |

## 3. PROVED: sum the third collision term across its 5-adic crossing

In [the prior derivation](../pollock_trillion_seed_small_form_20261203/README.md), fix \(g,f\), write \(\beta=3/16\), and keep both sides of the bound on \(\sum_{d<f}K(d)^\beta\):
\[
 \min\!\left(f X_j^\beta,\ \frac{f^{1-2\beta}Y_j^\beta}{1-2\beta}\right),
 \qquad X_j=X_0 5^{-j},\quad Y_j=Y_0 5^j .
\]
Writing \(r=5^{-\beta}\) makes this \(\min(A r^j,B r^{-j})\). The sum over all integer \(j\) is bounded by \(2\sqrt{AB}/(1-r)<8\sqrt{AB}\) by summing the two geometric tails outward from their crossing; \(r<3/4\) follows from \(5^3>(4/3)^{16}\). Inactive levels can be included in this upper bound. The other factors in this positive term are already bounded independently of the level. This replaces the former level-count factor \(\log M+12\) by 8. Also retain \(M^{-\beta\tau}\) from \(\sqrt{X_jY_j}\le 2\sqrt6 M^{1/2-\tau}/g\), previously discarded here. The updated [inherited Euler bound](../pollock_two_bound_nets_20261204/euler.py) thus yields
\[
 S_3\le8e^{2901}(\log M+12)^6M^{111/256+293/5000-\beta\tau}.
\]
The first and second collision bounds are unchanged.

## 4. Convert the exact norm tests to octahedral cutoffs

For the first two forms take \(\epsilon=16/10^7\); for the two prime-scale forms take \(\epsilon=26/10^7\). Keep the inherited lower factor \(C=12\epsilon/(9(22/7))\) on the selected norm. Normalize the new bad-word bound by \(CM^{1/2-\epsilon}\) to obtain \(b\); normalize the three collision bounds times 96 by the same quantity to obtain \(a_1,a_2,a_3\). The inherited second-moment criterion is \(2b+ba_1+ba_2+ba_3<1\). The [replay](check.js) uses BigInt, directed logarithm enclosures and a positive truncated exponential to bound the sum above. It checks monotonicity for larger norms as well.

| Form | Sufficient \(\log M\) | Outward upper ceiling for \(2b+\sum ba_i\) | Sufficient \(\log N\) |
|---|---:|---:|---:|
| 29, 33, 49 | 624500 | 0.966726 | 936770 |
| 33, 37, 41 | 593600 | 0.973298 | 890420 |
| 19, 23, 31 | 348500 | 0.604186 | 522770 |
| 19, 23, 27 | 352200 | 0.853144 | 528320 |

The normalization, pair positivity, least-squareclass selection and conversion \((3/2)\log M_{\min}+20\) are the inherited ones. The first two rows use the smooth scale selector for all targets; the last two use a moving prime scale, uniformly under Dirichlet GRH. This improves both ends while leaving a substantial seven-term gap. A missing smooth or prime chart is not evidence that a target needs eight.
