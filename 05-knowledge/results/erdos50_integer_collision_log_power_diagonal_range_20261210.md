# Exact-radical dominance extends to a power of log X above X^-2

**PROVED**, for scalar totient readings on actual integers. The earlier [exact-radical law](erdos50_integer_totient_collision_three_scales_20261210.md) supplies the diagonal constant \(K_k\). The observed \(2\)-adic cross-determinant obstruction also excludes an asymptotically relevant set of unequal radicals in a wider range. A [concurrent single-prime improvement](erdos50_ultrafine_totient_logarithmic_window_20261210.md) charges the minimum valuation across the entire cluster. The stronger multi-prime result in the final section gives **every \(\eta<1/(k-1)\)**; the intermediate one-prime estimate is included as a separate calculation.

For fixed integer \(k\ge2\) and \(\eta\ge0\), set \(h\le X^{-2}(\log X)^\eta\). Write
\[
 I_2(\beta)=\sup_{0<t<1}\left(1-\frac{t}{2-t}+\beta\log t\right),
 \qquad \beta=\eta/\log 2.
\]
If
\[
 \eta(k-1)<I_2(\eta/\log 2),
 \tag{1}
\]
the probability that \(k\) independent integers \(1\le n_i\le X\) have readings \(\varphi(n_i)/n_i\) of diameter at most \(h\) is asymptotic to \(K_k X^{1-k}\), uniformly for \(h\) in the stated range. The conclusion also holds for the scalar log reading, by the Lipschitz map to \(\varphi(n)/n\) and the unchanged equality diagonal. Condition (1) is sufficient, not claimed necessary. Its upper endpoint for \(k=2\) is about \(0.333782\); for \(k=3\) it is about \(0.225828\). For \(0<\beta<2\), the maximizing \(t\) solves \(\beta=2t/(2-t)^2\), a one-variable formula for checking a proposed exponent.

## A low valuation is necessary for an unequal pair

If two distinct squarefree radicals \(r,s\le X\) give readings within \(h\), their nonzero integer cross determinant \(\varphi(r)s-\varphi(s)r\) has size at most \(hX^2\). It is divisible by \(2^{\min(v_2\varphi(r),v_2\varphi(s))}\). Thus an off-diagonal cluster contains a *low* radical with
\[
 v_2\varphi(r)=\sum_{p\mid r,\ p\ {\rm odd}}v_2(p-1)
       \le \beta\log\log X
\]
(for \(hX^2<1\) there are no unequal radicals at all). Using the full \(v_2(p-1)\) will matter in the exponential moment.

Let \(P_{\rm low}\) be the fraction of integers whose radical is low. Put \(u=(\log\log X)^2\) and \(y=X^{1/u}\). Use the [Tenenbaum–Kubilius estimate](https://tenenb.perso.math.cnrs.fr/PPP/EK.pdf) as in the earlier actual-integer transfer: the vector of divisibility indicators for primes up to \(y\) differs from independent Bernoullis of means \(1/p\) by \(O(u^{-u}+X^{-1/2})\) in total variation, negligible against any fixed negative power of \(\log X\). Also \(\log\log y=(1+o(1))\log\log X\). Thus we may use this model for the lower tail of the *truncated* valuation \(V_y\), which is at most the full valuation.

For fixed \(0<t<1\), the independent transform is
\[
 \mathbb E t^{V_y}
   =\prod_{3\le p\le y}\left(1-\frac{1-t^{v_2(p-1)}}p\right)
   =(\log X)^{-(1-t/(2-t))+o(1)} .
\]
To see the constant, for each fixed \(j\ge1\) the primes with \(v_2(p-1)=j\) lie in the single reduced class \(1+2^j\bmod 2^{j+1}\), of prime density \(2^{-j}\). The prime reciprocal estimate in these fixed progressions gives the same proportions in logarithmic reciprocal mass. Truncating \(j\) has weighted error at most \(t^j\) times the total reciprocal mass. Hence the coefficient of \(\sum t^{v_2(p-1)}/p\) is \(\sum_{j\ge1}2^{-j}t^j=t/(2-t)\); the squares in the Euler product are summable. Markov's inequality for \(t^{V_y}\) yields
\[
 P_{\rm low}\ll (\log X)^{-I_2(\beta)+o(1)}
\]
(where a fixed approximate maximizer suffices whenever the inequality (1) is strict).

## Count close tuples without a worst multiplicity

Write \(m_r=\#\{n\le X:\operatorname{rad}(n)=r\}\). The exact-radical argument gives \(\sum_r m_r^J=O_J(X)\) at every fixed positive integer \(J\). The graph on radicals with readings within \(h\), including loops for convenience, has maximum degree \(O(1+hX^2)=O((\log X)^\eta)\), by the rational separation \(X^{-2}\). Let \(D_0\) be this degree bound. Orient all graph edges from low radicals, retaining loops. There are at most \(D_0 XP_{\rm low}\) oriented edges. Anchoring a tuple at a low radical and dropping all conditions except closeness to the anchor bounds the number of off-diagonal integer tuples by
\[
 kD_0^{k-2} \sum_{(r,s):\,r\ {\rm low},\ |W(r)-W(s)|\le h}
                            m_r m_s^{\,k-1}.
\]
Here \(W(r)=\varphi(r)/r\), and the power \(D_0^{k-2}\) is the elementary convexity estimate on the sum over neighbors. By Hölder over the edge set with any fixed integer \(J>k\), the weighted sum is at most
\[
 (D_0 X P_{\rm low})^{1-k/J}
        (D_0\sum_r m_r^J)^{1/J}
        (D_0\sum_s m_s^J)^{(k-1)/J}
 \ \ll_{J,k}\ D_0 X\,P_{\rm low}^{1-k/J}.
\]
Both degree bounds apply because the underlying graph is symmetric, even when only low-source edges are retained. Thus the full off-diagonal count is \(O_{J,k}(XD_0^{k-1}P_{\rm low}^{1-k/J})\). Under (1), take \(J\) so large that the exponent of \(\log X\) is negative. This is \(o(X)\). Equal radicals retain exactly the old asymptotic \(K_kX\), proving the claim after normalization.

## The multi-prime determinant gives \(\eta<1/(k-1)\)

For every fixed \(k\ge2\) the exact-radical asymptotic holds uniformly for all
\[
 0<h\le X^{-2}(\log X)^\eta,\qquad \eta<\frac1{k-1}.
 \tag{2}
\]
The strengthening uses simultaneous divisibilities at a finite bank of rational primes, with a different endpoint allowed to supply each divisibility. No interaction between the prime factors of different sampled integers is assumed.

For a finite set \(\mathcal P\) of prime labels and a radical \(r\), define
\[
 D_\ell(r)=\#\{p\mid r:p\equiv1\bmod\ell\},\qquad
 S_A(r)=\sum_{\ell\in A}(\log\ell)D_\ell(r)\quad(A\subseteq\mathcal P).
\]
Each \(\ell^{D_\ell(r)}\) divides \(\varphi(r)\), so for distinct close radicals \(r,s\),
\[
 \sum_{\ell\in\mathcal P}(\log\ell)\min(D_\ell(r),D_\ell(s))
       \ \le\ \eta\log\log X.
 \tag{3}
\]
Assign each label to the endpoint attaining its minimum, obtaining a partition \(A,\mathcal P\setminus A\). In particular \(S_A(r)\) and \(S_{\mathcal P\setminus A}(s)\) are each at most \(\eta\log\log X\).

Fix a real \(\lambda>0\), and put
\[
 g_\ell=1-\frac{1-\ell^{-\lambda}}{\ell-1},\qquad
 G(A)=\prod_{\ell\in A}g_\ell .
\]
For each fixed subset \(A\), the proportion of integers with \(S_A(\operatorname{rad} n)\le\eta\log\log X\) is at most
\[
 (\log X)^{-1+G(A)+\lambda\eta+o(1)}.
 \tag{4}
\]
To prove this, use the identical Kubilius truncation and the nonnegative partial sum over \(p\le y\). For a uniformly distributed reduced prime residue modulo \(\prod_{\ell\in A}\ell\), the events \(p\equiv1\bmod\ell\) have independent probabilities \(1/(\ell-1)\) by CRT, including the deterministic event at \(\ell=2\). Thus the mean value of \(\exp(-\lambda\sum_{\ell\in A}(\log\ell){\bf1}_{p\equiv1\bmod\ell})\) over reduced residues is \(G(A)\). In the independent prime model the Bernoulli transform is a product with logarithm \(-(1-G(A)+o(1))\log\log y\), using the reciprocal-prime law in that fixed modulus and the summability of \(p^{-2}\). Finitely many exceptional primes may be dropped. Markov's inequality gives (4), and the Kubilius error is negligible.

For any fixed \(\lambda>0\), the product \(G(\mathcal P)\) can be made as small as desired by taking sufficiently many **fixed** labels, since \(\sum_\ell (1-g_\ell)\) diverges by the reciprocal-prime sum. For every partition in (3), one of its sides has \(G\)-product at most \(\sqrt{G(\mathcal P)}\). Therefore every unequal edge has at least one endpoint in the union of the low-sum sets (4) for subsets with \(G(A)\le\sqrt{G(\mathcal P)}\). This is a finite union; its integer proportion is bounded by
\[
 (\log X)^{-1+\sqrt{G(\mathcal P)}+\lambda\eta+o(1)} .
\]
When \(\eta(k-1)<1\), first make \(\lambda\eta\) small, then make \(\sqrt{G(\mathcal P)}\) small by the fixed-bank choice, and finally take the moment power \(J\) large in the low-anchor Hölder bound above. That bound gives \(o(X)\) off-diagonal tuples. The diagonal still contributes \(K_kX\), proving (2). For pairs the new exponent cap is \(1\); for triples it is \(1/2\).

## Projected rational marks: mixed signs still give a logarithmic extension

The scalar range (2) was also obtained by a [concurrent assigned-minimum counting argument](https://github.com/eliottcassidy2000/math/commit/da4a568b6d4654e1771acad207239ee4a6abf103); the simultaneous-label scalar range (2) was independently recovered by an assigned-minimum spacing method in the same discussion. The low-endpoint proof here extends directly to vector readings with fixed rational residue marks, even with opposite signs in the projected reading.

Choose a rational linear functional and scale it so that its value \(w_a\) on each residue mark is a **nonzero integer**, also so for the finitely many exceptional-prime marks. Such a choice exists by avoiding finitely many rational hyperplanes. Put \(B=\max_a|w_a|\), including exceptions, and let \(\delta\) be the larger of the two sign proportions among the reduced classes. For the vector log-totient readings of the earlier integer collision note, the exact-radical asymptotic holds uniformly for
\[
 0<h\le X^{-2B}(\log X)^\eta,\qquad \eta<\frac{\delta}{k-1}.
 \tag{5}
\]
In particular a projection with one sign in every reduced class recovers the full logarithmic power \(1/(k-1)\) above its projected rational separation scale. The exponent \(2B\) may depend on the projection and is not claimed sharp for the vector norm.

Indeed the exponential of the projected reading at a radical \(r\) is the positive fraction
\[
 A_r/B_r=\prod_{p\mid r}(p/(p-1))^{w_p},
\]
with integer numerator and denominator each at most \(X^B\) before reduction. It distinguishes radicals by the largest differing prime, since every \(w_p\ne0\). A close vector pair gives projected log distance \(O(h)\), hence nonzero determinant \(A_rB_s-A_sB_r=O(hX^{2B})\), by the mean-value inequality for logarithms of the integer cross products. It also gives spacing at least \(X^{-2B}\) between distinct projected log values, so the graph of vector-close radicals has degree \(O(1+hX^{2B})\).

Choose the sign \(\sigma\) of proportion \(\delta\), and restrict \(D_\ell(r)\) to primes \(p\equiv1\bmod\ell\) of that sign. For the positive sign, each such factor contributes \(\ell\) through \(p-1\) in \(B_r\); for the negative sign, it contributes through \(A_r\). In either case the two cross terms give the minimum valuation across endpoints in (3), now with the chosen sign restriction and an \(O(1)\) change in its upper bound. Use a fixed bank \(\mathcal P\) disjoint from the primes dividing the residue modulus. The prime-residue mean in (4) is now \(1-\delta+\delta G(A)\), since the sign is determined modulo the original modulus and the \(\ell\)-tests occur in the coprime CRT coordinates. Thus one endpoint of every off-diagonal edge lies in an integer set of proportion at most
\[
 (\log X)^{-\delta+\delta\sqrt{G(\mathcal P)}+\lambda\eta+o(1)} .
\]
The same degree and high-moment estimate proves \(o(X)\) off-diagonal tuples whenever \(\eta(k-1)<\delta\); the exact-radical diagonal has the same \(K_k\) as before. This extension is specific to nonzero rational marks and a single fixed linear projection, not to arbitrary real marks permitting exact address collisions.

**Boundary:** this does not settle the critical log power or show that unequal ratios are absent below it. The argument controls their total contribution, not the first unequal neighbors.
