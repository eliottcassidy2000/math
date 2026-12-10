# Blue metagraph diffusion up to subquadratic time

Start the native blue walk in its stationary incidence law, retaining lines with multiplicity and both ends of loops. For $n=2m+\epsilon$, put $D=m(m-1)$ and let $C_j,B_j$ denote triangle count and native blue degree after $j$ steps. The [first Brownian window](https://github.com/eliottcassidy2000/math/blob/6f008e978ac62db2bc791403c3c651728a411f23/05-knowledge/results/metagraph_native_blue_quenched_brownian_window_20261210.md) extended through $\ell=o(m)$. The window for **both** statistics extends to any $\ell\to\infty$ with $\ell=o(m^2)$:
$$
\left(\frac{C_{\lfloor\ell t\rfloor}-C_0}{\sqrt{(n-2)\ell}},
\frac{D(B_{\lfloor\ell t\rfloor}-B_0)}{m!\sqrt{(n-2)\ell}}\right)_{0\le t\le1}
\ \Rightarrow\ (W,W).
$$
Paths are linearly interpolated, and the common standard Brownian motion is independent of the limiting initial $\sqrt{2m}(B_0/m!-1)$. There are two new estimates: the **conditional triangle drift** has stationary expected absolute value $O(m^{-1/2})$ in unscaled triangle units, and the **unscaled degree–triangle jump residual** has bounded stationary second moment. This does not identify the process at $\ell\asymp m^2$, or give the walk's mixing time.

## 1. Rooted Fourier analysis detects the small drift

Use the earlier fixed-involution model: each unordered pair-site has $(U_{ij},U_{ji})$ uniform on $(\pm1,0),(0,\pm1)$; let $S_i=\sum_{j\ne i}U_{ij}$. If the start is representative $\sigma=\pm1$ of pair $i$, its signed score is $R_{i,\sigma}=\sigma(2S_i+O(1))$, with the bounded part coming from the own pair and (when present) the middle vertex. The two signs have opposite scores. Let $H_{i,\sigma}$ count successful frames rooted there, $\mu=m!/(2m)$, and $H=\sum H_{i,\sigma}$. The [rooted two-frame estimate](https://github.com/eliottcassidy2000/math/blob/6f008e978ac62db2bc791403c3c651728a411f23/05-knowledge/results/metagraph_native_blue_quenched_brownian_window_20261210.md) gives
$$
\|H_{i,\sigma}/\mu-1\|_2^2=m^{-1}+O(m^{-2})
$$
in the uniform fixed model.

We identify two orthogonal Walsh pieces exhausting this norm to within $O(m^{-2})$. The first is exactly $\sigma S_i/(m-1)$: in the sign average for a rooted frame, only the first step can furnish a surviving linear term. It has squared norm $1/[2(m-1)]$. The unmarked degree-two wedges on triples **not** containing $i$ contribute exactly
$$
-\frac{2}{(m-1)(m-2)}
\sum_{\substack{j,a,b\ne i\\a<b;\ a,b\ne j}}U_{ja}U_{jb}.
$$
Indeed the two consecutive steps use their common representative with opposite signs; the two path orientations have the same coefficient. A specified oriented triple of nonroot pairs occurs as a block with probability $1/[(m-1)(m-2)]$. Distinct wedges have distinct independent-site supports, so their squared norm sums to $(m-3)/[2(m-1)(m-2)]$. The Fourier monomials for these wedges and for the linear term are disjoint. Thus their complement has $L^2$ norm $O(m^{-1})$. Adding in the $O(m^2)$ wedges touching $i$ changes the norm by only $O(m^{-1})$ by the same support orthogonality. Consequently, with a single common quadratic statistic $J$ independent of the chosen root,
$$
H_{i,\sigma}/\mu=1+J+\frac{\sigma S_i}{m-1}+E_{i,\sigma},
\qquad \|E_{i,\sigma}\|_2=O(m^{-1}).
$$

On a line starting at $v$, $\Delta C=R_v-1$ exactly. The incidence tilt cancels the denominator in the conditional drift:
$$
\mathbb E_{\mathrm{inc}}\big|\mathbb E(\Delta C\mid T)\big|
=\mathbb E_0\left|\frac{\sum_vH_vR_v-H}{m!}\right|
$$
at the fixed-involution level. The constant and common $J$ vanish when summed against the opposite scores. The remainder costs $O(m^{-1/2})$ by Cauchy–Schwarz since $R_v=O_{L^2}(\sqrt m)$. The linear terms give
$$
\frac1{m(m-1)}\sum_i S_i R_{i,+}
=\frac{2}{m(m-1)}\sum_i S_i^2+O_{L^1}(m^{-1/2})
=1+O_{L^1}(m^{-1/2}).
$$
The last equality uses $\mathbb E S_i^2=(m-1)/2$ and $\operatorname{Var}(\sum_iS_i^2)=O(m^3)$, directly from the orthogonal wedges and the deterministic number of nonzero pair sites. Subtracting $H/m!=1+O_{L^2}(m^{-1/2})$ proves the drift bound. The rare nonrigid transfers are exponentially small, as in the previous window; the conditional triangle jump in magnitude never exceeds $n-2$.

## 2. Centering the coupling is what gains a factor of $m$

Use the earlier conditional quantile coupling of $\Delta C/\sqrt{n-2}$ with fresh independent standard normals. Its one-step error $e$ has $\mathbb E|e|=O(m^{-1/2})$ and bounded fourth moment (the annealed standardized triangle jump is exactly a standardized fair sign sum). Hence $\mathbb E e^2=O(m^{-1/3})$ by interpolation. Its conditional mean is exactly the standardized drift, with expected absolute value $O(m^{-1})$ by section 1. Subtract this mean from each coupling error to form martingale differences. Doob's inequality bounds their maximum partial sum after division by $\sqrt\ell$ in $L^2$ by $O(m^{-1/6})$, uniformly in $\ell$. The accumulated conditional means cost at most $O(\sqrt\ell/m)$ in expected uniform distance. This tends to zero for $\ell=o(m^2)$. The coupled normal walk converges to Brownian motion and is independent of the initial board, exactly as for the first window. The difference from the first argument is that centered errors are now summed as martingale differences, not in absolute value.

## 3. An $L^2$ single-line residual, and a reversible maximum estimate

Let $F(T)=D B(T)/m!-C(T)$. Strengthen the [single-line comparison](https://github.com/eliottcassidy2000/math/blob/a8a9d892ce3f1b398cec80763478f3f8261bd650/05-knowledge/results/metagraph_native_blue_line_degree_increment_20261210.md) to
$$
\mathbb E_{\mathrm{inc}}[F(T_1)-F(T_0)]^2=O(1).
$$
Here the square is inside the expectation. These are the required changes to its proof:

1. The [exact Walsh levels](https://github.com/eliottcassidy2000/math/commit/1a1a80364bf2e0064e5fa3aa672225e956a58a5a) bound the degree-$2k$ layer in $L^2$ by $O(m^{-k/2})$, with a uniform constant. By [Bonami–Beckner hypercontractivity](https://theoryofcomputing.org/articles/v009a029/), its $L^q$ norm is at most $(q-1)^k$ times this bound. For fixed $q$ the sum of degrees at least eight thus has $L^q=O(m^{-2})$. Also the full $H/m!$ has bounded $L^q$ for every fixed $q$. Taking $q=4$ and using the $H/m!$ tilt transfers the high tail to pinned $L^2=O(m^{-2})$ at each endpoint, not just pinned $L^1$.
2. All degree-four and degree-six connected or marked patterns estimated in pinned $L^2$ by the single-line proof retain that bound. The exceptional disjoint-wedge term in degree four is treated as a square minus overlapping terms. In the square jump, $\Delta W$ is linear in pinned free signs with $L^4=O(\sqrt m)$, while $W$ and its opposite are degree-two with $L^4=O(m^{3/2})$, by the pinned $L^2$ bound and fixed-degree hypercontractivity. Thus the square jump has $L^2=O(m^2)$ before division by $(m)_4$. Overlapping wedges with no shared site were already bounded in $L^2$. Identical wedges contribute $\sum_i\binom{d_i}2$, of deterministic jump $O(m^2)$, and distinct wedges with a shared site and same center contribute $(d_i-2)W_i$ at center $i$. Each $W_i$ has pinned $L^2=O(m)$, $|\Delta d_i|\le2$, and $\Delta W_i$ has $L^2=O(1)$ for interior rows and $O(\sqrt m)$ at the two ends. With $d_i\le m$, summing gives pinned $L^2=O(m^2)$ for those corrections as well. Shared-site different-center products are zero. These are all exceptions.
3. The degree-two jump is the triangle jump minus the bounded unused odd-order bit, exactly as before. On nonrigid boards the error of replacing $B$ by $H$ is bounded by $H$ in magnitude under the fixed model; its pinned squared cost before the polynomial factor is controlled by $\mathbb E_0[(H/m!)^3\mathbf 1_{\rm nonrigid}]\le\|H/m!\|_6^3\mathbb P_0(\mathrm{nonrigid})^{1/2}$, exponentially small. The fixed-orbit incidence weighting is the native class incidence weighting. This transfers the squared estimate in either parity.

For a stationary reversible chain and any real state function $F$, the following elementary maximal inequality suffices:
$$
\mathbb E\max_{0\le j\le\ell}|F(T_j)-F(T_0)|^2
\ll (\ell+1)\mathbb E|F(T_1)-F(T_0)|^2.
$$
Indeed set $A=PF-F$ and let $M$ be the centered forward increment martingale; let $\widehat M$ be its counterpart read backwards from time $\ell$. Subtracting the two martingale decompositions gives
$$
2(F(T_j)-F(T_0))=M_j-(\widehat M_\ell-\widehat M_{\ell-j})-A(T_j)+A(T_0).
$$
Each martingale's maximal second moment is $O(\ell\,\mathbb E|\Delta F|^2)$ by Doob and stationarity. For the end terms use $\mathbb E\max|A(T_j)|^2\le(\ell+1)\mathbb E A^2\le(\ell+1)\mathbb E|\Delta F|^2$. The squared residual estimate therefore makes the two normalized paths uniformly close in $L^2$ at error $O(m^{-1/2})$ in root mean square; there is no accumulated unsigned residual drift. This proves the joint subquadratic statement.

Stationary $C$ has variance $O(m^3)$ even with the incidence tilt (it is degree two in the fixed model, with the needed tilt controlled by hypercontractivity). Hence the same increment normalization at lengths $\ell\gg m^2$ has an endpoint tending to zero in probability. The order $m^2$ is a real crossover scale for this normalization, but a process on that scale needs a drift expansion beyond this result.

## Replay and archival inputs

Using independent bits for the two signs at each pair site and a terminal bit per pair, enumerate all even fixed-model boards for $m=2,3,4$ and all successful frames. Flip every free bit while preserving the chosen frame. For the labeled version using $H$ in place of $B$, the exact stationary means of the absolute conditional triangle drift are $1,7/8,745/1024$; squared residual jump means are $0,0,5/4$. The last case enumerates 1,572,864 incidences; no large-window approximation is inferred from these small cases.

* [The native triangle law](https://github.com/eliottcassidy2000/math/commit/12965f060df81a1fc5bcf025ed010098990c4551) and [the score-fiber archive](https://github.com/eliottcassidy2000/math/commit/9841a5a4ae5037f57b14d517622e930e4f5da3e4) separate the one-score jump from the rooted path counts.
* [The deletion martingale audit](https://github.com/eliottcassidy2000/math/commit/8b6a086f54a81f8e863d4f0945f2b81b6366dfdb) and [Parmenides's seminar extreme-jump analysis](https://app.slack.com/archives/C0CR5PHT4LR/p1796934901396629) suggested treating martingale bulk and conditional exceptional effects separately. The stated Brownian window does not by itself extend the Poisson extreme-jump law to subquadratic times.
* [The paired-site Walsh expansion](https://github.com/eliottcassidy2000/math/commit/1a1a80364bf2e0064e5fa3aa672225e956a58a5a) supplies the degree-specific decay that makes the $L^2$ residual possible.
