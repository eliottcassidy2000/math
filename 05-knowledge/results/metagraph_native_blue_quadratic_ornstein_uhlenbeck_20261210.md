# Quadratic-time Ornstein–Uhlenbeck limit of the native blue metagraph walk

Consider the same stationary native blue incidence walk as in the [subquadratic Brownian theorem](https://github.com/eliottcassidy2000/math/blob/9135c17c96904c2903f8461632070ded9ec28cdf/05-knowledge/results/metagraph_native_blue_subquadratic_brownian_window_20261210.md). The tournament order is $n=2m+\epsilon$, $\epsilon=0$ or $1$. Lines retain multiplicity, and loops retain two incidences. Write $C_j$ for cyclic triangle count, $B_j$ for native blue degree, $D=m(m-1)$, and bars for means under the stationary incidence law.

**Theorem.** On the time grid $j/m^2$, linearly interpolate the processes
$$
Z^C_m=\frac{\sqrt2}{m^{3/2}}(C_j-\bar C),
\qquad
Z^B_m=\frac{\sqrt2}{m^{3/2}}\frac{D}{m!}(B_j-\bar B).
$$
On every fixed bounded time interval they converge jointly to $(Z,Z)$, the same stationary unit-variance Ornstein–Uhlenbeck process
$$
dZ=-2Z\,dt+2\,dW,\qquad Z(0)\sim N(0,1),\qquad W\perp Z(0).
$$
Thus the limiting lag covariance is $e^{-2|t-s|}$. A stronger one-step estimate says the normalized triangle statistic is a spectral quasimode: for the stationary transition operator $P$ and $g=(C-\bar C)/\sqrt{\operatorname{Var}(C)}$,
$$
\|[m^2(I-P)-2]g\|_2=O(m^{-1/2}).
$$
Its spectral mass for $m^2(I-P)$ outside any fixed $\delta$-neighborhood of 2 is $O(1/(m\delta^2))$. This describes these observables and a spectral mode they see, not the full spectral gap, global mixing, connectedness, or extreme-value dynamics.

## 1. The odd root count factors to third order

Use the fixed reversing involution and the independent pair-site variables $U_{ij}$ of the [Walsh model for A000568](https://github.com/eliottcassidy2000/math/commit/1a1a80364bf2e0064e5fa3aa672225e956a58a5a). Each pair-site quadruple is $(1,0),(-1,0),(0,1),(0,-1)$ with equal probability. Put
$$
S_i=\sum_{j\ne i}U_{ij},\quad d_i=\sum_{j\ne i}U_{ij}^2,\quad
Q=\sum_i(S_i^2-d_i),\quad J=-Q/D,\quad L_i=S_i/(m-1).
$$
For the two roots $i,+$ and $i,-$ let $H_{i,+},H_{i,-}$ count successful frames, $\mu=m!/(2m)$, and $H=\sum H_{i,\pm}$. The key refinement of the rooted expansion is
$$
G_i=\frac{H_{i,+}-H_{i,-}}{2\mu}=L_i(1+J)+E_i,\qquad
\|E_i\|_4=O(m^{-3/2})
\tag{1}
$$
under the uniform fixed-involution law.

A parity observation eliminates all even degrees. In a product of selected step factors and possibly the terminal mark, every chosen endpoint contributes one representative sign. All nonroot signs have to appear an even number of times. Thus the rooted difference, which selects odd root parity, is supported only on odd Walsh degrees of the true independent edge bits. The degree-one term is exactly $L_i$.

For degree three, first choose the one root step and a disjoint unmarked wedge. If that root step goes to $j$ and the wedge is centered at $k$ with leaves $a,b$, the coefficient of $U_{ij}U_{ka}U_{kb}$ is $-2/(m-1)_3$: pin the first transition, contract the wedge, and allow either orientation of the wedge. These terms give $L_iJ$ to error $O_{L^2}(m^{-3/2})$. In detail, the coefficient in $L_iJ$ is $-2/[(m-1)D]$, a relative $1+O(m^{-1})$ change, and $\|L_iJ\|_2=O(m^{-1})$ by the fourth moments of its linear and quadratic factors. Terms in that product with an overlap of labels but still three different sites have $O(m^3)$ embeddings at fixed root and bounded multiplicity per site support. If the root edge is a repeated site, the other-center product vanishes by $U_{ij}U_{ji}=0$; the root-centered repeated-site sum is exactly $(d_i-1)S_i$, of $L^2$ norm $O(m^{3/2})$, before the $O(m^{-3})$ coefficient. The other true degree-three terms are a length-three root run, or a root edge and a disjoint one-step marked terminal run. Each has $O(m^3)$ embeddings, coefficient $O(m^{-3})$, and bounded multiplicity per independent-site support, and therefore has norm $O_{L^2}(m^{-3/2})$. All these fixed-degree estimates hold also in $L^4$ by cube hypercontractivity.

For clarity the higher odd layers can be bounded directly, without assuming that the total rooted remainder is small enough. Expand the rooted two-frame moment by conditioning on one particular successful rooted frame, then average the representative signs of the second, fixing the root sign as in the [exact rooted moment](https://github.com/eliottcassidy2000/math/blob/6f008e978ac62db2bc791403c3c651728a411f23/05-knowledge/results/metagraph_native_blue_quenched_brownian_window_20261210.md). As usual a degree-$d$ term of this moment gives the squared norm of Walsh level $d$ of the rooted count. At odd $d$ an odd root run is required; free runs have even length. If the terminal mark is chosen its terminal run is odd (unless the entire chain is one anchored run, handled separately). For each run the sign incidence assignment is unique, propagated from the leaves. Write $\delta=0,1$ for the terminal mark, $e=d-\delta$ for actual edges, and $c$ for the free runs. The number of placements for fixed run lengths is at most $\binom{m-1-d}{c}$: the root run is at the beginning, any marked run is at the end, and the free runs have mandatory gaps. Contracting the runs permits at most $2^c$ orientations and has probability at most $2^c/(m-1)_d$ including any forced terminal block. The all-chain exception with terminal mark has factorially small weight, since the second order must be the pinned one. Each surviving common edge contributes a factor $1/2$. The number of run-length choices is at most $O(2^d)$, and
$$
\frac{\binom{m-1-d}{c}}{(m-1)_d}
\le\frac1{c!(m-1)_{d-c}},\qquad d-c\ge(d+1)/2.
$$
Use $\sup_c2^c/c!<\infty$ and $(m-1)_r\ge((m-1)/e_{\rm Euler})^r$ by the geometric mean of descending factors and the factorial bound. This gives a uniform squared norm $O((C/m)^{(d+1)/2})$ for odd degree $d$, with absolute $C$. Summing $L^4$ norms for $d\ge5$ by the [Bonami–Beckner inequality](https://theoryofcomputing.org/articles/v009a029/) gives $O(m^{-3/2})$. This proves (1).

## 2. The actual conditional drift coefficient is two

Let $R_i$ be the full signed score of the positive representative. Write $R_i=2S_i+K_i$; the bounded extra signs $K_i$ are centered and independent of the pair-site bits and across pairs. The negative score is $-R_i$. The triangle jump is exactly $R_v-1$ for start $v$. Thus, after multiplying by the incidence tilt $H/m!$, the conditional drift is the numerator
$$
N(T)=\frac1m\sum_i G_iR_i-H/m!.
$$
The sum of the $E_iR_i$ terms divided by $m$ is $O_{L^2}(m^{-1})$ from (1) and $\|R_i\|_4=O(\sqrt m)$. Moreover $\sum_i S_iK_i=O_{L^4}(m)$ by independent marks and degree-two hypercontractivity. Because $\sum_i d_i=D/2$, the linear-root score sum is $1+2Q/D+O_{L^4}(m^{-1})$. The [unrooted Walsh estimate](https://github.com/eliottcassidy2000/math/commit/1a1a80364bf2e0064e5fa3aa672225e956a58a5a) and the same level-to-$L^q$ upgrade give $H/m!=1+J+O_{L^4}(m^{-1})$. It follows that
$$
N(T)=(1+J)(1+2Q/D)-H/m!+O_{L^2}(m^{-1})
=\frac{2Q}{D}+O_{L^2}(m^{-1}).
$$
In particular the cubic rooted correction $L_iJ$ matters: without it the linear calculation would give a spurious coefficient three.

The score-square formula for triangles gives $C-\bar C=-Q+O_{L^4}(m)$ in the fixed model. To see this, expand $\sum_iR_i^2/4$: the cross term $\sum S_iK_i$ is $O_{L^4}(m)$, $K_i^2$ are bounded, and $\sum d_i$ is constant. The difference between the incidence and fixed-model triangle means is $O(m)$ by Cauchy–Schwarz with the tilt $H/m!-1=O_{L^2}(m^{-1/2})$. Thus $N+(H/m!)\,2(C-\bar C)/D=O_{L^2}(m^{-1})$, including the product $Q(H/m!-1)/D$.

Where $H/m!\ge1/2$, divide the last equality and transfer its norm to the incidence law, using one factor of the tilt to cancel one inverse factor. The complement has arbitrarily high inverse-polynomial rarity since $\|H/m!-1\|_q=O_q(m^{-1/2})$ for each fixed $q$ by the exact Walsh levels. On it both the conditional drift and $2(C-\bar C)/D$ are $O(m)$, so taking $q\ge8$ handles the $L^2$ transfer there. The exponentially small nonrigid sector is again immaterial. Thus under the stationary native law,
$$
\left\|\mathbb E(\Delta C\mid T)+\frac{2}{D}(C-\bar C)\right\|_2=O(m^{-1}).
\tag{2}
$$
The variance is asymptotic to $m^3/2$ by the variance of $Q$, the bounded remainder above and the incidence tilt. Dividing (2) by the standard deviation and multiplying by $m^2$ gives the claimed spectral residual. The spectral mass bound follows by integrating the squared residual against the spectral measure of the reversible operator.

## 3. The process at quadratic time

Use the same fresh-normal coupling as in the [subquadratic result](https://github.com/eliottcassidy2000/math/blob/9135c17c96904c2903f8461632070ded9ec28cdf/05-knowledge/results/metagraph_native_blue_subquadratic_brownian_window_20261210.md). After subtracting their conditional means, the standardized coupling errors have one-step second moment $o(1)$. With $O(m^2)$ steps and increment multiplier $\sqrt{2(n-2)}/m^{3/2}\sim2/m$, their cumulative martingale is $o_P(1)$ uniformly on bounded time intervals by Doob. The coupled i.i.d. normals, independent of the initial board, converge to $2W$ on that time scale. The remaining conditional mean is given by (2); its error summed over $O(m^2)$ steps, after triangle normalization, is $O_{L^1}(m^{-1/2})$.

The scaled process therefore satisfies, uniformly at grid times on bounded intervals,
$$
Z^C_m(t)=Z^C_m(0)+\frac{\sqrt{2(n-2)}}{m^{3/2}}
 \sum_{j\le m^2t}\xi_j
 -\frac{2}{D}\sum_{j< m^2t} Z^C_m(j/m^2)+o_P(1),
$$
with the drift sum over the completed steps. The discrete linear solution map is stable in uniform norm by Grönwall since $m^2/D\to1$. The Gaussian interpolations converge to $2W$, the drift sum is a Riemann sum, and the initial law tends to $N(0,1)$ independently. For example one can compare the discrete solution with the continuous integral equation on a coupling where the Gaussian drivers converge uniformly; continuity of the limiting solution gives uniform Riemann-sum consistency, and Grönwall controls the difference. This proves the stated OU limit. The interpolation error for triangle count is deterministically $O(m^{-1/2})$ on this scale.

The [reversible maximum estimate for the degree–triangle residual](https://github.com/eliottcassidy2000/math/blob/9135c17c96904c2903f8461632070ded9ec28cdf/05-knowledge/results/metagraph_native_blue_subquadratic_brownian_window_20261210.md) makes their normalized increment paths uniformly $o_P(1)$ apart also at quadratic time. Their centered initial difference is $O_{L^2}(m^{-1/2})$, by the unrooted Walsh remainder and the same score-square comparison (using fixed $L^q$ bounds to transfer to incidence). Thus the degree has the same limiting process, not just the same increment law.

## Replay and archive context

Enumerating all even fixed-involution labeled boards and successful frames for $m=2,3,4$ gives expected absolute uncorrected conditional drifts $1,0.875,0.7275390625$. With the correction $2(C-\bar C)/D$, the corresponding values are $0.25,0.4791667,0.3859863$. These calculations use actual labeled frame incidences, not collapsed graph adjacency. They check the drift statistic but are not presented as evidence for a finite-size OU approximation.

* [March's reversible wiggly-metagraph audit](https://github.com/eliottcassidy2000/math/commit/fb36dd89ef4c897e1b9952499b06d46b018422bd) asked which statistics behave like eigenfunctions. The chain there was a different, edit-based kernel; the present coefficient is obtained for the native blue kernel.
* [March's score-fiber analysis](https://github.com/eliottcassidy2000/math/commit/9841a5a4ae5037f57b14d517622e930e4f5da3e4) suggested separating score from rooted multiplicity, while [the signed Krawtchouk archive](https://github.com/eliottcassidy2000/math/commit/68d6c81a4d1c0ca6cc0660e99e9bc63d96fee772) suggested isolating exactly the root-odd sector.
* The seminar's [Witt height tests](https://app.slack.com/archives/C0CR5PHT4LR/p1796935131955179) and [native extreme-parent process](https://app.slack.com/archives/C0CR5PHT4LR/p1796935136057129) distinguish behavior visible at lower precision or on a shorter clock from the behavior at the next scale. The OU law is for the two aggregate observables and leaves the quadratic-time extreme process open.
