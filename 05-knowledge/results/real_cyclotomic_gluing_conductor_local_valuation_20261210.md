# The conductor of real cyclotomic chart gluing

December 10, 2026. The [multi-chart Smith law](real_cyclotomic_multichart_gluing_exact_smith_20261210.md) measures how many additive obstruction digits survive in total. The conductor answers a different question: **how deep must a modification on just one chart be before it glues without changing any other chart?** On a chain it distinguishes earlier ramified charts from later charts, even though each pairwise additive defect is elementary.

For a finite set \(I\) of indices \(\ge3\), write \(R_n=\mathbb Z[\theta_n]\), \(\theta_n=2\cos(2\pi/n)\), and let \(A\) be the image of the single polynomial ring on the product \(S=\prod_{n\in I}R_n\). Its conductor, the largest \(S\)-ideal inside \(A\), has on chart \(n\) the ideal
\[
\mathfrak c_n=\left(\prod_{m\in I\setminus\{n\}}\Psi_m(\theta_n)\right)R_n .
\]
Indeed a polynomial supported on chart \(n\) is divisible by every other monic chart polynomial, hence by their product over \(\mathbb Z[t]\) (divide by the monic product and use rational coprimality). Conversely any value in this displayed ideal is realized by a polynomial with that support. The sum of these supported ideals is the conductor.

## Local budget on one chain

Fix \(p\), and restrict to indices with the same \(p\)-free part \(u\), ordered \(n_1,\ldots,n_s\) by increasing \(p\)-exponent. Put \(d_i=\varphi(n_i)/2\). At every prime of chart \(n_i\) above \(p\), with \(v_p(p)=1\), the conductor value is
\[
\boxed{\ v_p(\mathfrak c_{n_i})=(s-i)+\frac{\sum_{j<i}d_j}{d_i}\ } .
\]
Other \(p\)-free parts contribute units by the [pairwise resultant computation](real_cyclotomic_multichart_gluing_exact_smith_20261210.md). Every later index contributes one, since the later polynomial equals \(p\) times a unit on the earlier chart. The new part is that every earlier index \(n_j=u p^a\) contributes \(d_j/d_i\) on the later index \(n_i=u p^b\), \(a<b\).

To see it, work in a common cyclotomic extension at a chosen prime above \(p\). Write \(\zeta_i=\tau\xi_i\), with \(\tau\) primitive of order \(u\) and \(\xi_i\) primitive of order \(p^b\). Every root of the earlier real polynomial comes from an inverse pair of earlier roots of unity \(\zeta_j\), and
\[
(\zeta_i+\zeta_i^{-1})-(\zeta_j+\zeta_j^{-1})
=(\zeta_i-\zeta_j)\bigl(1-(\zeta_i\zeta_j)^{-1}\bigr).
\]
If \(u>2\), the contributing inverse pairs are exactly those with one tame part \(\tau\) and the other \(\tau^{-1}\). Choose the representative of tame part \(\tau\) in each pair. There are \(\varphi(p^a)\) of these; the first factor has valuation \(1/\varphi(p^b)\), as the quotient of the two wild parts is a primitive \(p^b\)-th root, while the second is a unit since \(\tau^2\ne1\). Every other inverse pair gives two units. If \(u=1\) or \(2\), both factors in every real root difference have valuation \(1/\varphi(p^b)\); now there are \(\varphi(p^a)/2\) inverse pairs. Both cases give \(d_j/d_i\). Here \(\varphi(1)=1\), and the sole-wild \(u\le2\) case only uses indices \(n_j\ge3\). The normalized valuation of \(1-\xi_i\) follows by multiplying its unit-conjugate factors to get \(\Phi_{p^b}(1)=p\).

These valuations specify actual local ideals: \(R_n\) is the real cyclotomic integer ring. One way to see the latter from the ordinary cyclotomic integer ring is to write every element uniquely as \(a+\zeta_n b\) over \(\mathbb Z[\theta_n]\), using the quadratic relation; invariance under inversion forces \(b=0\).

## Two small charts as controls

- For \(3,6,12\) at \(p=2\), the conductor is \((4,4,2)\) in \(\mathbb Z_2\times\mathbb Z_2\times\mathbb Z_2[\sqrt3]\). This sharpens the earlier example: neither of the two linear charts can be edited in isolation by only a factor of two, although the total additive defect has just one order-four component.
- For \(3,9,27\) at \(p=3\), the normalized conductor valuations are \(2,4/3,4/9\). In their respective uniformizers these are powers \(2,4,4\), since the real ramification degrees are \(1,3,9\). The additive quotient instead has one order-nine and three order-three components. These are complementary readouts of the same gluing, not interchangeable statistics.

This is a finite exact test for an integral comparison formalism. It does not construct the global arithmetic shtuka.
