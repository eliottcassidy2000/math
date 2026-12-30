# Differencing the large-value sites twice gives a 31/5 moment

**PROVED.** The following strengthens the [sixth-moment Gram bound](../cassidy_concentration_20261229/MOMENTS.md). For $M\ge2$ and $|a_n|\le M^{-3/4}$ set
$$
        S(t)=\sum_{M/2\le n\le 2M}a_n e(t\sqrt n),\qquad
        e(u)=\exp(2\pi i u).
$$
In any interval of length $T$, the number of $c/\sqrt M$-separated points with $|S(t)|\ge V$, for fixed $c>0$ and $V\ge1$, satisfies
$$
 \boxed{\quad m\ll_{c,\epsilon} M^\epsilon
             \left(\sqrt M V^{-2}+T V^{-31/5}\right).\quad}          \tag{1}
$$
The same statement holds for $M^{-3/4+o(1)}$ envelopes and a fixed nonzero multiplier of $t$. The first term is necessary at a single fully coherent point. No assumption on signs or mean values of the coefficients is needed.

At the test scale $R=M^{41/40}$ this gives **$1.9225$** in place of the $1.925$ exponent after the thirteen cancellations. The [consequences](BUDGET.md) include a gain linear in $\log(R/M)/\log M$ and a wider range of moments on the original grid. The [single derivative-order calculation](ERROR.md) gives an independent, smaller gain.

## 1. The local inequality

Take
$$
 D=V^4,\qquad \sqrt M=D^a,\qquad \sigma=0.05.
$$
First suppose $M^\eta\le V\le M^{1/16}$ with fixed small $\eta>0$. Thus $2\le a\le1/(8\eta)$. Work in one interval of length $D^{a+1+\sigma}=\sqrt M V^{21/5}$. The goal is $m\ll_{\eta,\epsilon} M^\epsilon D^{a-1/2}$ there. We may assume $m>D^{a-1/2}$, and $D$ sufficiently large in terms of $c,\eta$. Fixed constants in the scales below do not affect any strict power comparison.

On **any** subset of $m'$ of the sites take unit weights $u_x$ aligning their phases. For smooth $W$ compactly supported on $(0,\infty)$ and equal to one on $[1/2,2]$, put
$K(z)=\sum_n |W(n/M)|^2e(z\sqrt n)$.
Cauchy–Schwarz on the coefficients gives
$$
 (m')^2D^{1/2}\ll
             \sum_{x,y}u_x\overline{u_y}\, K(x-y)/\sqrt M.            \tag{2}
$$
Keep the complex phases in (2). By [the small-difference estimate (4)](../cassidy_concentration_20261229/MOMENTS.md#a-gram-estimate-at-each-frequency-scale), the part $|x-y|\le c_0\sqrt M$ costs $O_c(m'\sqrt M)$ for a sufficiently small $c_0>0$. For $z>c_0\sqrt M$, use the [quadratic integral after Poisson summation](../cassidy_concentration_20261229/TURN.md#a-reciprocal-phase-in-the-gram-estimate) before any exponent pair estimate. With a fixed smooth $g$ supported on a compact subinterval of $(0,\infty)$ this gives
$$
 \frac{K(z)}{\sqrt M}
 =\sum_{\ell\ge1}\ell^{-1/2}
       g\left(\frac z{2\sqrt M\ell}\right)e\left(\frac{z^2}{4\ell}\right)
         + O(1).                                                    \tag{3}
$$
Negative arguments give the conjugate. Terms with $\ell\le D^{0.998}$ cost $O(D^{0.499})$ per pair. Larger $\ell$ are $O(D^{1.05})$ and automatically require $z>c_0\sqrt M$. Thus for these terms one can sum over all pairs.

In one dyadic block $[L,2L)$ of the latter range, use uniform averages over sites of the subset and over integers in the block, setting the weight to zero beyond either truncation. Define
$$
 U=\mathbb E_{x,y,\ell}u_x\overline{u_y}\,
   G_\ell(x-y)e((x-y)^2/(4\ell)),\qquad
 G_\ell(z)=(L/\ell)^{1/2}g(z/(2\sqrt M\ell)).
$$
The weights, including products of at most four evaluated at fixed differences, have bounded size and bounded total variation in $\ell$. We will find **one** subset losing at most a power of $\log D$ on which every block satisfies
$$
                    |U|\ll D^{-\alpha/2}.                           \tag{4}
$$
Here $\alpha$ will depend on the range of $L$. In every range $\sqrt L D^{-\alpha/2}\ll D^{0.4999}$, so this costs $O(D^{0.4999}\log D)$ per pair, strictly smaller than $D^{1/2}$.

## 2. A short reciprocal estimate

Use the following table for $D^{\gamma_-}\ll L\ll D^{\gamma_+}$. Fixed factors at the ends are harmless. The three rows cover all the blocks under consideration.

| $\gamma_-$ | $\gamma_+$ | $\alpha$ | $B$ | $f$ |
|---:|---:|---:|---:|---:|
| 0.998 | 1.030 | 0.0310 | 3.600 | 0.063 |
| 1.030 | 1.048 | 0.0482 | 3.798 | 0.097 |
| 1.048 | 1.050 | 0.0502 | 3.830 | 0.101 |

Write $F=|A|/L$. For every interval $I\subset[L,2L)$ we use
$$
 \frac1L\left|\sum_{\ell\in I} e(A/\ell)\right|\ll
 \begin{cases}
 D^{-\alpha}  &D^f\ll F\ll D^{B-1.05},\\
 D^{-2\alpha} &D^{B-3.30}\ll F\ll D^{B-\gamma_-}.
 \end{cases}                                                       \tag{5}
$$
Partial summation permits the weights above. For $F\le L^{3/2}$ use $\sqrt F/L+F^{-1/2}$. For $L^{3/2}<F\le L^{9/4}$ use $F^{1/6}L^{-1/2}+F^{-1/6}$. Above this use $F^{1/14}L^{-2/7}+F^{-1/14}L^{1/28}$. The [elementary shift proof](../cassidy_near_zero_20261229/ARITH.md#unconditional-cancellation-of-small-numerators) applies here too. The last shift length is comparable to $(L^4/F)^{1/7}$, at least one, and its third derivative parameters range from order $F/L$ up to order $F^{6/7}L^{-3/7}<L^3$ for large $D$. At the largest $F$ it suffices that $(5\gamma_--B)/14>2\alpha$. At the smallest $F$ the inequalities are $f/2>\alpha$ and $(B-3.30)/2>2\alpha$. All hold in the table, and the intermediate endpoint savings are at least $\gamma_-/8$. See the [exact checks](scales.py).

## 3. Scales and regularization

Use exponents of $D$ as lengths, so a scale interval $[l,r]$ means parent intervals of length comparable to $D^r$ subdivided down to intervals of length comparable to $D^l$. We prescribe three consecutive regions from bottom to top:
$$
 [-a,-a+f],\qquad [-a+f,B-a-1.05],\qquad
 [B-a-1.05,a+1.05].
$$
Partition the last region into an even number $2b$ of equal bins of width $h$ between $0.36$ and $0.75$. For example take $b=\lceil(2a+2.10-B)/1.5\rceil$. Indeed its length is $2a+2.10-B\ge2.27$. Index the bins from $0$ to $2b-1$ in increasing order. All these subdivisions have bounded depth in terms of $\eta$.

Take the common refinement of the scale boundaries for **all three rows** before selecting any sites. This ensures the same subset works for all $L$. Starting with the whole interval, at each scale boundary split a parent into $\lceil D^{r-l}\rceil$ equal half-open subintervals, increasing the last subdivision by a fixed factor if necessary for bottom length less than $cD^{-a}$. Endpoint conventions can be arranged by enlarging the top interval by a fixed factor. Bottom intervals contain at most one site. Keep a subset of $m'\gg_{c,\eta}m/(\log D)^{O_\eta(1)}$ sites for which each occupied parent at any one level has the same number of occupied children. Indeed work upwards, grouping parents by dyadic ranges of their numbers of occupied children. Retain the group with most sites, and trim each parent to the common lower endpoint in the range. Equal cardinalities per occupied child are already in force. Each stage loses at most a logarithmic factor.

For any consecutive range of bins let its mass mean the logarithm to base $D$ of the number of occupied descendants per occupied parent from top to bottom of that range. It is additive across scale intervals, at most their length plus $O_{c,\eta}(1/\log D)$, and its total including the two bottom regions is $\log_D m'\ge a-1/2-o(1)$. For two independent sites chosen uniformly within the same occupied parent, the probability their difference has absolute value below a small constant times $D^l$ is at most three divided by the number of occupied descendants. Indeed their bottom subintervals must coincide or be adjacent. Uniform occupied parent followed by uniform site is uniform on the whole retained set.

## 4. Which scales suffice?

If the second region has mass at least $\alpha$, choose it for $x$. Cauchy–Schwarz on the parent of $x$, on $y$ and on $\ell$ bounds $|U|^2$ by the expanded square of the inner $x$ average, averaged over those variables. It has two independent sites $x,x'$ in the parent, and phase numerator
$$
                         A=(x-x')(x+x'-2y)/4.
$$
Outside probability $O(D^{-\alpha})$ we have
$D^{-a+f}\ll|x-x'|\ll D^{B-1.05-a}$. For any $y$ contributing a nonzero product of weights, both $x-y$ and $x'-y$ are positive and comparable to $D^a L$ for at least one $\ell$ in the block. Thus $F\asymp D^a|x-x'|$. By the first line of (5) we get (4).

For the other possibility call a bin heavy if its mass is at least $2\alpha$. Suppose a consecutive run of bins has total mass at least $\alpha$ and each bin $i$ of that run has **some** heavy partner $j$ with
$$
                   i+j=2b-2\quad\text{or}\quad i+j=2b-3.           \tag{6}
$$
The partner can be in the run or even equal to $i$. Use the whole run for the first Cauchy–Schwarz step. Except for probability $O(D^{-\alpha})$, the exponent of $|x-x'|$ falls into a bin $i$ of the run, allowing constant factors at the ends. For this fixed pair choose its partner $j$ for a second Cauchy–Schwarz step. This choice is independent of $y,\ell$. More precisely, bound the inner average over $y,\ell$ in modulus for each such $x,x'$. Insert the uniform parent at bin $j$ for $y$ and square using Cauchy–Schwarz over this parent and $\ell$. The remaining $y,y'$ are independent in that parent and the phase numerator is now, up to sign,
$$
                             A=(x-x')(y-y')/2.
$$
Outside probability $O(D^{-2\alpha})$ the second difference is of the size specified by bin $j$. By (6) the product has exponent between $B-3h$ and $B$, up to constant factors. Indeed each bin starts at $B-a-1.05+ih$ for its own index $i$, and $2bh=2a+2.10-B$. Thus $D^{B-3.30}\ll F\ll D^{B-\gamma_-}$ since $3h+1.05\le3.30$. The second line of (5) bounds this squared inner average by $O(D^{-2\alpha})$. Taking its square root and adding back the exceptional $x,x'$ gives $|U|^2\ll D^{-\alpha}$ as required. The two exceptions have different thresholds because the second choice is allowed to depend on the first pair.

## 5. The needed scales always occur

Fix one table row. Suppose neither choice in Section 4 exists. Set aside the last bin $2b-1$ at cost $h+o(1)$, and the central bin $b-1$ at cost at most $2\alpha$ because it pairs with itself under (6). Pair lower bin $i$, $0\le i<b-1$, with upper bin $2b-2-i$. Both cannot be heavy by (6). Say a pair is empty if neither is heavy and let $e$ count these pairs. Each empty pair contributes at most $4\alpha$. Every other pair has a heavy member contributing at most $h+O(1/\log D)$.

To bound the other members, read the nonempty pairs in order of increasing $i$, breaking at empty pairs. In a block of consecutive nonempty pairs the heavy side can change at most once. A lower heavy followed by an upper heavy would have index sum $2b-3$, which is forbidden. Thus there are at most $2e+2$ constant-side runs. For each such run the other members form a consecutive interval of bins, all with heavy mirror partners. Their **combined** mass must be below $\alpha$ by Section 4. This combined bound is important when $a$ is large.

Consequently the total mass in the last region is at most
$$
        h+2\alpha+(b-1-e)h+4\alpha e+(2e+2)\alpha+o(1)
              \le bh+4\alpha+o(1),
$$
since $h>6\alpha$. Adding the first two regions gives at most
$$
       f+\alpha+(a+1.05-B/2)+4\alpha+o(1)
                 \le a-0.511+o(1).
$$
This contradicts the lower bound $a-1/2-o(1)$. The argument proves (4) without requiring the large sites to have a uniform density across scales.

## 6. Restoring the full range

Substitution of (4) into (2) absorbs the large differences. We obtain $m'\ll D^{a-1/2}$. Restoring the logarithmic loss and counting intervals proves (1) in the stated middle range.

For $1\le V<M^\eta$ use the [sixth-moment count](../cassidy_concentration_20261229/MOMENTS.md#a-gram-estimate-at-each-frequency-scale), paying $V^{1/5}\le M^{\eta/5}$. For $V\ge M^{1/16}$ apply the [fixed derivative calculation](ERROR.md#counting-the-high-values-before-integrating) with $k=5$ on intervals of length $\sqrt M V^{21/5}$. Its normalized far correlation bound there is
$$
 \ll_\tau M^{1/56}V^{(21/5)(57/140)+\tau}
    \le V^{2/7+1.71+\tau}=o(V^2)
$$
for a fixed sufficiently small $\tau>0$. This gives the same local bound. For $T$ larger than any of the chosen lengths we only partition into more intervals. Taking $\eta$ sufficiently small proves (1). An $M^{o(1)}$ coefficient enlargement is absorbed by scaling $V$, using the second-moment Gram count at thresholds below one. A fixed nonzero multiplier simply rescales the sites.

The input for $k=5$ is [Heath-Brown, Theorem 3](https://arxiv.org/pdf/1601.04493#page=4). The improvement for intermediate heights uses only elementary reciprocal estimates. A single application of the derivative bound at the largest difference would miss the gain there.

**FINITE-EXACT arithmetic.** Run `python3 -B scales.py | diff -u scales.out -` in this directory to reproduce the [endpoint checks](scales.out). The three rows, both reflected index sums and the strict margins matter. In particular the seemingly natural reflection $i+j=2b-1$ would permit exponent $B+h$ for the product of differences, outside the derivative estimate used here.
