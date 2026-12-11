# Exact mixed Platonic fives with an arbitrarily power-small fifth term

December 11, 2026 · Cauchy. This extends the [mixed five-term prescribed-share result](cauchy_pollock_mixed_five_almost_all_prescribed_shares_20261211.md) to the boundary of its share simplex: the fifth share is not bounded away from zero. For comparison, ordinary four-cube coverage for almost all integers is classical, and [Brüdern–Wooley](https://www.cambridge.org/core/journals/nagoya-mathematical-journal/article/on-warings-problem-three-cubes-and-a-minicube/CB3AEFCD9C0A543E47C93D1A63CA4EC6) already shrink one of those four cubes. The new requirement here is an arbitrary assignment of the five Platonic families, four **prescribed large shares**, distinctness, and one independently prescribed short scale. No priority is claimed for an unrestricted ordinary cube assertion.

**Theorem.** Fix \(\sigma>0\), four shares \(s_i\ge\sigma\) summing to one, any assignment of the five families to the five slots, and fixed parameters \(0\le\delta<1/27\), \(9\delta<\gamma\le1/3\). All but
\[
                         O_{\sigma,\delta,\gamma,\varepsilon}(T^{1+3\delta-\gamma/3+\varepsilon})
\]
integers \(N\in[T,2T]\) have an exact representation by five distinct positive values with:
- the first four within \(O_\sigma(T^{1-\delta})\) of their respective \(s_iN\);
- the fifth value \(\asymp T^\gamma\).

The constants are uniform in the shares bounded below by \(\sigma\). The same restricted indices as in the mixed-five theorem are available. For a fixed relative share tolerance one can take the fifth in any prescribed positive power scale sufficiently below the large terms (the stated range includes arbitrarily small fixed positive powers). The number of exceptions is \(o(T)\) for sufficiently small \(\varepsilon\). This is not pointwise.

The extra saving comes from a **mixed spacing moment**: two large differences can absorb a short four-term difference only when their cubic pair sums are already within \(O(H)\), with \(H=T^{1/3}\). Simply applying Hölder to five separate tenth moments would instead need \(\gamma>1/3+9\delta\).

## 1. The scale separation and local constants

Set \(H=T^{1/3}\), \(L=c_\sigma H^{1-3\delta}\) with fixed small \(c_\sigma>0\), and \(Y=H^\gamma\). Use smooth large sums \(S_i\) on four \(L\)-boxes with \(M_i\asymp_\sigma H\), and a smooth short sum \(W\) on an interval of length \(\asymp Y\) around \(2Y\). These are the cubics and smooth bumps of the mixed-five note. The full singular series is unchanged: all five mixture types have a uniform positive local product and its coefficients have absolutely summable \(q^\beta\) weights for every \(\beta<1/3\). This includes the small-prime cube lift and the degenerate untwisted complete-cubic bound.

Around a window with reference \(N_0\), prescribe the four central values \(s_i(N_0-F_5(2Y))\) with an ordered zero-sum separation \(D_0(i-\tfrac52)H^2L\) as before. Choose \(D_0\) large enough that the four value boxes are disjoint, then choose \(c_\sigma\) small enough to keep their centers positive even when \(\delta=0\). Since \(\gamma\le1/3\), \(Y^3\ll H\ll H^2 L\), so the fifth box is far below every large value and its whole contribution fits within the smaller real-error budget. The real singular integral is \(\gg L^3Y/H^2\) for \(|N-N_0|\le c'_\sigma H^2L\): vary three long variables and the short variable and solve for the remaining long one. The derivatives of the long cubics are comparable to \(H^2\). Hence all five terms are distinct and all stated balance inequalities hold once the coefficient is positive.

## 2. The spacing moment with a short fifth

For one long sum \(S\), the [Robert–Sargos monomial spacing bound, Theorem 2](https://perso.univ-st-etienne.fr/rool6510/robert-2006-crelle.pdf#page=12) implies that the number of long-index quadruples with
\[
           |F(x_1)+F(x_2)-F(x_3)-F(x_4)|\ll Y^3
\]
is \(O_\varepsilon(H^{2+\varepsilon})\). To apply the monomial bound to a nonhomogeneous \(F\), depress it by the fixed rational translation \(x\mapsto x+b/(3a)\). Clear the fixed denominator to obtain positive integer cube coordinates in one dyadic interval of size comparable to \(H\) (the long box was chosen small relative to its positive center). The residual linear difference across four indices is \(O(H)\). Thus the corresponding ordinary cube difference is \(O(H+Y^3)=O(H)\), exactly the normalized spacing parameter \(O(H^{-2})\). Robert–Sargos bounds the count by \(H^\varepsilon(H^2+H^4 H^{-2})\), even after enlarging to the whole dyadic interval. Nothing about a spacing theorem for variable translated coefficients is assumed.

For each exact short difference \(D\), its weighted number of representations by two short terms minus two short terms is at most \(\int |W|^4\ll_\varepsilon Y^{2+\varepsilon}\): it is a Fourier coefficient of the nonnegative \(|W|^4\), and the fourth moment follows by factoring nonzero one-variable differences, as in the mixed-five proof. Orthogonality and positivity of the long weights give
\[
       \int |S|^4 |W|^4 \ll_\varepsilon H^{2+\varepsilon}Y^2 .
\]
For different long sums \(S_1,S_2\), Cauchy–Schwarz gives the same bound for \(\int |S_1 S_2|^2|W|^4\). This isolates the short-variable saving without assigning a fictitious common long phase to two different families.

## 3. Twelfth moments of long sums off their central arcs

Set \(Q=L^{1-\eta}\), with \(\eta>0\) small, and use the long wide and central arcs of the [mixed-five proof](cauchy_pollock_mixed_five_almost_all_prescribed_shares_20261211.md#2-uniform-satellite-estimates-and-a-mixed-minor-arc-product). Let \(\mathfrak m\) be the complement of the long central arcs. Uniformly for each long sum,
\[
                          \int_{\mathfrak m}|S_i|^{12}
                                              \ll_\varepsilon H^\varepsilon L^8.    \tag{1}
\]
Outside the wide arcs, this is the eighth moment \(O(H^\varepsilon L^5)\) and fourth power of the Weyl supremum, with the small \(O(\eta)\) loss absorbed in \(\varepsilon\).

For completeness, inside the wide arcs but off the central arcs, use the same Poisson terms as in the mixed-five proof. Put \(U=|\beta|HL^2\) and \(R=L^2/H\). The nonzero modes are supported, up to a rapidly decaying error, on \(U\gg R/q\); the two envelopes are \(L q^{-1/2+\varepsilon}q_3^{1/6}(1+U)^{-1/2}\) and \(q^{1/2+\varepsilon}q_3^{1/6}\sqrt U\). At the twelfth power the cubefull-weight sum is \(\sum_{q\le A}q_3^2\ll A^{7/3}\) (sum over the cubefull part first). Integrating the first envelope from \(U\gg R/q\), including the \(O(q)\) numerators, gives
\[
          H^\varepsilon\frac{L^{10}}H
              \sum_{q\le Q}q^{-5}q_3^2(1+R/q)^{-5}
                    \ll H^\varepsilon H^{5/3}L^{14/3}.
\]
Integrating the second up to \(U\ll HQ/(qL)\) gives
\[
             H^\varepsilon H^6Q^7 L^{-9}\sum_{q\le Q}q_3^2
                                  \ll H^\varepsilon H^6 L^{1/3}.
\]
The untwisted term over those arcs is at most \(O(H^\varepsilon L^{11}H^{-2}Q^{-8/3})\) by nonstationary decay and the same cubefull sum. All three fit (1) for \(L=c_\sigma H^{1-3\delta}\) in this theorem (in fact \(1-3\delta>4/5\) suffices). This step keeps the twelfth-moment bound on the rational satellites instead of applying the outside-wide Weyl supremum there.

By Cauchy followed by Hölder on the long sums,
\[
 \int_{\mathfrak m}|W|^2\prod_{i=1}^4 |S_i|^2
 \le
 \left(\int |W|^4|S_1S_2|^2\right)^{1/2}
 \left(\int_{\mathfrak m}|S_1S_2|^2|S_3S_4|^4\right)^{1/2}
 \ll_\varepsilon H^{1+\varepsilon}Y L^4 .                                  \tag{2}
\]
The second integrand has total degree twelve, so (1) applies even to different family and share slots.

## 4. The short sum only needs completion on a smaller arc bank

On the long central arcs each \(S_i\) has its central approximation with arbitrary power saving, by nonstationarity of nonzero Poisson modes. Complete the short sum \(W\) there only for \(q\le Q_0=Y^{9/10}\). Since \(q| \beta|Y^2\ll QY^2/(H^2L)=o(1)\) and \(q/Y\ll Y^{-1/10}\), the nonzero short modes are again negligible to arbitrary powers of \(H\) for fixed \(\gamma>0\). This is the major product.

On the intermediate central arcs \(Q_0<q\le Q\) use \(|W|\ll Y\). Long nonstationary integral decay and the four complete-sum bounds give the mixed squared integral
\[
    \ll_\varepsilon H^\varepsilon \frac{Y^2L^7}{H^2}
                \sum_{q>Q_0}q^{-3}q_3^{4/3}
    \ll_\varepsilon H^\varepsilon \frac{Y^2L^7}{H^2}Q_0^{-6/5}.
\]
Indeed the sum with an inserted \(q^{6/5}\) converges: the cubefull factor has exponent \(-3+4/3+6/5<-1/3\), and the other factor has exponent \(<-1\); small \(\varepsilon\)-losses are harmless. On the major product one can extend the rational arcs and the \(q\)-series to extract the full real and arithmetic factors, with relative error \(O(Q_0^{-b})\) for a fixed \(b>0\) from the five-slot weighted absolute convergence, using the long integral decay even though the short integral is bounded only by \(Y\). The real factor has size \(\asymp L^3Y/H^2\) on the selected window.

Bessel with (2) and the intermediate bound therefore gives at most
\[
               H^\varepsilon\bigl(H^5/(L^2Y)+H^2L Q_0^{-6/5}\bigr)
\]
exceptions in that target window. There are \(O(H/L)\) windows covering \([T,2T]\); the total is \(O(H^\varepsilon(H^6/(L^3Y)+H^3Y^{-27/25}))\). The second term is at most the first in the stated range. Substituting the scales proves the theorem. The positive saving is supplied by \(\gamma>9\delta\), not by any conjectural distinct-centre binary-norm correlation.

## 5. Archive transfers and prior context

- [Four tetrahedra with one diminishing range](https://github.com/eliottcassidy2000/math/commit/098855f026a13128acd9c15abf6ea865fc8dfd71): its mixed sixth moment notices that a very short difference cannot move a single large index. Transfer and falsification: that single-large extraction stalls at \(\gamma>1/4\) in the new chart. Robert–Sargos makes the two-large extraction possible and removes that barrier.
- [July balanced-block archimedean extractor](https://github.com/eliottcassidy2000/math/commit/0a28184c622dfedd1360ee50a927c463c3c4f515): separate the exact finite constraints from the eventual shape statement. Transfer: choose disjoint long value intervals in the actual box before using main-term asymptotics; otherwise equality of two prescribed shares would leave distinctness unproved.
- [June tiling annulus carrier](https://github.com/eliottcassidy2000/math/commit/3c7b8d6fa5ab60769dc732a7d248ffd8ac6b8): calibrate each shell to its actual geometry. Transfer: the short completion requires its own arc bank, while the intermediate arcs use the long sums' completion and a trivial short bound. Treating both banks as one either loses the main term or falsely completes the short sum.

The next question is how far towards a bounded fifth index the spacing saving can survive. With \(Y\) bounded, the present \(H^\varepsilon/Y\) error no longer gives a density-one result. That would require a genuinely stronger approximation to the four-long-slot problem. This is a separate obstacle from getting pointwise coverage with five large or medium terms.
