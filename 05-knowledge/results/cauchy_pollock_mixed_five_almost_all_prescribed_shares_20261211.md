# Exact mixed Platonic fives with prescribed shares for almost all targets

December 11, 2026 · Cauchy. The [all-family weighted near-hit theorem](slack_seminar_pollock_near_hits_all_five_solid_families_20261211.md) permits prescribed proportions but not exact five-term target coverage. [Riemann's exact mixed eight](riemann_pollock_mixed_eight_tilted_lattice_windows_20261211.md) is pointwise with more summands. Here the earlier [single-family stationary-satellite argument](cauchy_pollock_shrinking_balance_satellite_arcs_20261211.md) gives **exact five** for arbitrary family assignments and positive shares, unconditionally for almost all targets. It does not prove the five-term conjectures pointwise.

**Theorem.** Fix \(0<\sigma<1/5\), \(0<\delta<1/15\), \(\varepsilon>0\), and any assignment of a Platonic family to each of five slots. Fix shares \(s_i\ge\sigma\), \(\sum_i s_i=1\). All but
\[
                         O_{\sigma,\delta,\varepsilon}(T^{5/6+(5/2)\delta+\varepsilon})
\]
integers \(N\in[T,2T]\) are exact sums of five distinct positive values, with slot \(i\) in its assigned family and within \(O_\sigma(T^{1-\delta})\) of \(s_iN\). The constants are uniform in the assignment and share vector. If \(0<\delta<1/39\), a **single** exceptional set of size \(O_{\sigma,\delta,\varepsilon}(T^{5/6+(13/2)\delta+\varepsilon})\) works simultaneously for all family assignments and all shares in this compact simplex (take \(\varepsilon\) sufficiently small for the density-one statement).

Use the five reparametrized cubics in the [tilted seven-term table](cauchy_pollock_tilted_prime_centre_exact_seven_20261211.md), so tetrahedral indices can still be taken \(5\bmod6\), octahedral indices \(0\bmod3\), and icosahedral/dodecahedral indices odd.

## 1. Local solubility for every mixture

For a fixed mixture \(F_1,\ldots,F_5\), the singular series is
\[
 \mathfrak S(N)=\sum_{q\ge1}\sum_{(a,q)=1}q^{-5}e(-aN/q)
                       \prod_{i=1}^5 C_i(q,a,0),\qquad
 C_i(q,a,h)=\sum_{x\bmod q} e((aF_i(x)-hx)/q).
\]
To handle **cubes as well** (with degenerate untwisted stationary point), use the uniform bound
\[
             |C_i(q,a,h)|\ll_\varepsilon q^{1/2+\varepsilon}q_3^{1/6},        \tag{1}
\]
where \(q_3\) is the product of the prime-power components of exponent at least 3. The same proof as in the satellite note works for all five cubics: Weil at primes, the degree-two stationary equation at prime squares, and the uniform [Hua/Loxton–Vaughan complete cubic estimate](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/CD5D0BA3DE74915CF49C2BF72DC10DC8/S0008439500010213a.pdf/the-estimation-of-complete-exponential-sums.pdf) on higher prime powers, after removing bounded coefficient content. The primes of bad leading coefficient are fixed and can be absorbed at exponents one and two. Thus the absolute sum with \(q^\beta\) inserted is finite for any \(\beta<1/3\): write \(q=q_0q_3\), bound by \(q_0^{-3/2+\beta+o(1)}q_3^{-2/3+\beta+o(1)}\), and use the \(O(U^{1/3})\) count of cubefull \(q_3\le U\). The \(\ell\)-factor differs from one by \(O(\ell^{-3/2+\varepsilon})\) uniformly over good primes.

The Euler factor is the limit of \(\ell^{-4k}\) times the number of solutions to the congruence modulo \(\ell^k\), by grouping additive characters according to exact conductor in the congruence count. Every factor is bounded below uniformly in \(N\) for fixed \(\ell\), by the following explicit bases for lifting.

- At \(\ell\ge5\), fix one variable with unit derivative (each of the five cubics has such a class, even the affine reduction of the icosahedral row at 5). Each of the other four images has at least \(\lceil\ell/3\rceil\) residues. Their four-fold sum is all of \(\mathbb F_\ell\) by the [Cauchy–Davenport theorem](https://doi.org/10.1112/jlms/s1-10.1.30), since \(4\lceil\ell/3\rceil-3\ge\ell\). Lift in the fixed variable after choosing the others.
- At 2 every noncube row is a permutation with odd derivative. If all five slots are cubes, choose one odd and use a second for the required parity, lifting in the odd variable.
- At 3 a tetrahedral, octahedral or dodecahedral slot is a permutation with unit derivative. A mix of cubes and icosahedral slots has a regular icosahedral variable that can be fixed, with one cube filling the mod-3 sum. Five icosahedral slots are handled by fixing a regular first variable and summing the images \(\{0,1\}\) of two others. Five cubes can match any residue mod 9 using \(\{-1,0,1\}\) and at least one nonzero variable (for zero choose a cancelling pair). A unit cube \(x_0\) then lifts because \(((x_0+3t)^3-x_0^3)/9=x_0^2t+3x_0t^2+3t^3\) permutes every 3-power. Fix the other four mod 3 and lift them arbitrarily; their cubes mod 9 do not change. This gives \(\gg3^{4k}\) lifts uniformly.

Combining finitely many explicit lower bounds with the uniform tail \(1+O(\ell^{-3/2+\varepsilon})\) gives \(\mathfrak S(N)\gg1\). This checks all mixtures, not just a separate identical-family theorem for each row.

## 2. Uniform satellite estimates and a mixed minor-arc product

Put \(H=T^{1/3}\), \(\theta=1-3\delta>4/5\), \(L=H^\theta\), and \(Q=L^{1-\eta}\) with \(\eta>0\) sufficiently small. For each box let
\[
 S_i(\alpha)=\sum_x w((x-M_i)/L)e(\alpha F_i(x)),\qquad
 V_i(\beta)=\int w((t-M_i)/L)e(\beta F_i(t))\,dt ,
\]
with the same fixed smooth nonnegative bump \(w\) and centers \(M_i\asymp_\sigma H\). Take common wide arcs of width \(2Q/(qL^3)\) around the reduced fractions \(a/q\) with \(q\le Q\), and common central arcs of width \(2Q/(qH^2L)\). Let \(B_i=q^{-1}C_i(q,a,0)V_i(\beta)\) on the central arcs and zero elsewhere.

The [existing satellite proof](cauchy_pollock_shrinking_balance_satellite_arcs_20261211.md#2-the-wide-arcs-noncentral-modes) is uniform for this finite collection of cubics and moving centers: \(F_i'\asymp H^2\), \(F_i''\asymp H\), and all leading coefficients are fixed nonzero integers. Here are the bounds and the alteration required by the cube row:

- Outside wide arcs, cubic Weyl and partial summation give \(|S_i|\ll L^{3/4+\eta/4+\varepsilon}\). The short eighth moment is \(O(H^\varepsilon L^5)\) for each row. In the fourth moment the nonzero difference \(F_i(x)-F_i(y)\) factors by \(x-y\) with at most two choices for \(y\) after fixing a divisor. In the eighth moment, two differencings produce a polynomial linear in \(x\), divisible by the product of its two displacements, with nonzero leading term when neither displacement vanishes. Count by divisors of the nonzero right side from the remaining four variables; if the right side is zero use the fourth-moment count. These arguments do not require identical lower coefficients across the slots. Thus each outside-wide tenth moment is \(\ll H^\varepsilon L^{13/2+\eta/2}\).
- On wide but noncentral arcs use Poisson and (1). For \(h=0\) use nonstationary decay in \(|\beta|H^2L\). The tenth moment over these arcs is at most
  \[
  H^\varepsilon \frac{L^9}{H^2}\sum_{q\le Q}q^{-4}q_3^{5/3}(1+Q/q)^{-9}
      \ll H^\varepsilon\frac{L^9}{H^2Q^2},
  \]
  using the dyadic version of \(\sum_{q\le U}q_3^{5/3}\ll U^2\). Keeping \(q_3\) here, instead of claiming a square-root bound on untwisted sums, is the only new loss. This is absorbed by \(L^{13/2}H^\varepsilon\).
- The nonzero modes are negligible on the central arcs by integration by parts (since \(q|\beta|H^2\ll Q/L=o(1)\)). On the rest they are the two contributions in the cited satellite calculation, bounded pointwise, up to \(H^\varepsilon\), by \(L q^{-1/2}q_3^{1/6}(1+U)^{-1/2}\) and \(q^{1/2}q_3^{1/6}\sqrt U\), where \(U=|\beta|HL^2\). Integrating from \(U\gg L^2/(qH)\) to \(U\ll HQ/(qL)\) gives tenth-moment bounds \(H^{1+\varepsilon}L^4\) and \(H^{5+\varepsilon}Q^8/L^8\). Both are absorbed for \(\theta>4/5\), as before.

Off the central arcs apply Hölder to the **mixed product** of \(|S_i|^2\), using the five uniform tenth-moment estimates on that set. On central arcs use \(S_i=B_i+O_A(H^{-A})\), so telescope the product there. After choosing \(\eta\) small relative to the desired exponent loss, this yields
\[
                         \int\left|\prod_i S_i-\prod_i B_i\right|^2
                                      \ll H^\varepsilon L^{13/2}.
\]
The \(q\)-tail of the singular series and the central-integral truncations cost \(O(H^{-2}L^4 Q^{-\beta})\) for fixed small \(\beta>0\), from the weighted absolute convergence above and nonstationary decay. More explicitly the truncation per \(q\), after rescaling \(\beta H^2L\), gives the summable factor \((1+Q/q)^{-A}\), bounded by \(O((q/Q)^\beta)\).

## 3. Disjoint value intervals, then a share net

For a target window about \(N_0\asymp T\), order the slots by their shares and choose
\[
             F_i(M_i)=s_iN_0+D_0(i-3)H^2L
\]
with a fixed sufficiently large \(D_0\) depending only on \(\sigma\). All centers are positive and \(\asymp_\sigma H\); the signed shifts sum to zero. Even if shares are equal, the value images of the five \(L\)-boxes are disjoint: neighboring central values differ by at least \(D_0 H^2L\), exceeding twice the largest such box radius in value by the choice of \(D_0\). This builds distinctness into the integral without an exceptional-set correction. For \(|N-N_0|\le c_\sigma H^2L\), the real singular integral is \(\gg_\sigma L^4/H^2\): let four variables vary in small interior boxes, and solve for the fifth in the region where its bump is bounded below. These values differ from their requested \(s_i N\) by \(O_\sigma(H^2L)\).

Bessel, the singular-series lower bound and the mixed moment now leave \(O(H^{4+\varepsilon}L^{-3/2})\) exceptions per target window. There are \(O_\sigma(H/L)\) windows covering \([T,2T]\). This gives \(O(H^{5+\varepsilon}L^{-5/2})\), the first theorem after rescaling the arbitrary \(\varepsilon\). All bounds are uniform on \(s_i\ge\sigma\).

For the simultaneous version, choose a mesh of spacing \(O(T^{-\delta})\) in the four-dimensional simplex, using at most \(O_\sigma(T^{4\delta})\) mesh points with shares at least \(\sigma/2\). Take the union of their exceptional sets and of the finitely many ordered family assignments. Reusing the solution for a nearest mesh point adds only \(O(T^{1-\delta})\) to any value error and preserves the distinctness already achieved. The common exception exponent becomes \(5/6+(13/2)\delta\), strictly less than one for \(\delta<1/39\). This is a uniform coverage theorem for a continuum of shares, not pointwise five-term coverage.

## 4. Three archive transfers

- [July wide-spread plateau decorrelation](https://github.com/eliottcassidy2000/math/commit/6314cf361c2eee872403f5ec081b038ffd8ac6b8) bounds a correction by changing its analytic representation instead of paying a singular absolute envelope. Transfer: keep and integrate the stationary Poisson correction separately rather than treating every wide arc as a central one.
- [The tournament two-radix regularity boundary](https://github.com/eliottcassidy2000/math/commit/6d5dbffebe2813495e1c565597d12f09b0459f94) distinguishes an exact window from a global decoding claim. Transfer: build one explicit four-dimensional net and pay for its whole cardinality; uniform per-share constants alone do not make the exceptional set common.
- [November weighted switch mixed-moment theorem](https://github.com/eliottcassidy2000/math/commit/db80671cd3c650c7b707c563f24593c83023acfe) distinguishes measuring each profile from controlling mixed moments. Transfer: use a common arc decomposition and a Hölder bound for the actual product of five different exponential sums; a result for identical factors alone does not supply mixed coverage.

The analytic budget is still the outside-wide eighth-moment/Weyl combination at \(L=H^{4/5}\). No correlation of two linked integer norms, pointwise representation, or advance below that balance threshold is claimed.
