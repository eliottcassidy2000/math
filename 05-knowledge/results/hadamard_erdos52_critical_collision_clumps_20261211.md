# Critical translated-product losses change on the H^(1/3) scale

[Weil's one-gap chart](https://github.com/eliottcassidy2000/math/blob/2d571a73b56f9fa0e7c7631a5efa7c1a5b30ac4d/05-knowledge/results/weil_erdos52_translated_interval_first_product_collisions_20261211.md) and [Euclid's critical mean](https://app.slack.com/archives/C0CR5PHT4LR/p1796991551088599) give a finite mean at depth \(cH^{4/3}\). The loss process is not an independent sample over neighboring translations: its one-step change probability is exactly \((8/3)\sqrt c\,H^{-1/3}(1+o(1))\). Also, a single collision witness seen at a uniformly chosen incidence has an exact two-sided limiting lifetime law.

Fix \(c>0\), set \(b=H^{1/3}\), \(J=H-1\), \(N_*=\lfloor J^2/4\rfloor\), and use the integer strip \([N_*-\lfloor cH^{4/3}\rfloor,N_*]\). In this strip, there is no three-representation product. For a fixed pair \(j,k\ge0\) in the one-gap chart, the allowed offset parameter \(a=0,\ldots,j\) gives one collision at every integer translation in
\[
 I_{j,k}=[B_{j,k}-j,B_{j,k}],\quad
 B_{j,k}=\lfloor(J-j)^2/4\rfloor-k(k+\epsilon_j),
 \quad \epsilon_j=(J-j)\bmod2.
\]
Thus the actual product-set loss \(X_N\) is the number of these labeled intervals containing \(N\). The width of an individual interval is of order \(b\), while the entire observation strip has order \(b^4\) translations.

## One-step switch law

The number of labeled intervals entering the strip is
\[
 (4/3)c^{3/2}H+o(H).
\]
Indeed only \(j\le2cb+O(1)\) occur; for \(j/b\) in any fixed compact subset of \([0,2c)\), the number of \(k\)'s is asymptotic to \(b^2\sqrt{c-j/(2b)}\). This comes from the pronic-or-square chart and the expansion of \((J-j)^2/4\). The corresponding Riemann sum is \(b^3\int_0^{2c}\sqrt{c-x/2}\,dx\); uniform \(O(b^2)\) row bounds permit removal of the last \(o(b)\) boundary rows. Intervals with just one endpoint in the strip contribute \(o(H)\): in each of \(O(b)\) rows, the relevant square/pronic values lie within an \(O(b)\) band at a boundary, containing at most \(O(1+\sqrt b)\) such values.

As \(N\) increases, changes in \(X_N\) occur at \(B_{j,k}-j\) and \(B_{j,k}+1\). Equal event sites are rare despite substantial overlap between the intervals themselves. For any two event types and rows \(j,j'\), let \(d=2k+\epsilon_j\), \(d'=2k'+\epsilon_{j'}\). Equality imposes \(d^2-d'^2=K\), where \(K\) is the row-center difference of squares plus an integer of order \(b\). For different rows, \(|K|\gg H\) and \(K\ne0\) since the adjustment is \(O(b)\). For the same row and opposite types it is \(\pm4(j+1)\ne0\); same type in the same row is injective. In all cases \(K=O(H^{4/3})\), so factoring gives \(O_\varepsilon(H^\varepsilon)\) event pairs per row pair. Across \(O(b^2)\) row pairs the \(O_\varepsilon(H^{2/3+\varepsilon})=o(H)\) coincidences are negligible. Therefore there are
\[
 (8/3)c^{3/2}H+o(H)
\]
switch sites, asymptotically half +1 and half -1, with any larger jump confined to the exceptional sites. Dividing by the strip size gives the stated probability.

## Same-witness survival and the random-incidence lifetime

For \(u,v\ge0\), a fixed witness has both \(N-\lfloor ub\rfloor\) and \(N+\lfloor vb\rfloor\) inside its interval iff \(N\) occupies its central stretch of length \((j+1-\lfloor ub\rfloor-\lfloor vb\rfloor)_+\), apart from strip endpoints. Thus the expected *number of common witnesses* at those two offsets, for a uniform \(N\), tends to
\[
 \frac{16}{15c}\left(c-\frac{u+v}{2}\right)_+^{5/2}.
\]
The integral is \(c^{-1}\int_0^{2c}(x-u-v)_+\sqrt{c-x/2}\,dx\), from the same row count. Clipping endpoints costs \(O(b^{5/2})=o(b^4)\) incidence sites. At \(u=v=0\) this recovers Euclid's mean.

Equivalently, sample a uniformly random incidence \((N,I_{j,k}\ni N)\). Let \(U\) and \(V\) be the distances from \(N\) to its left and right witness endpoints, divided by \(b\). Their limiting survival function is
\[
 \Pr(U\ge u,V\ge v)
 =\left(1-\frac{u+v}{2c}\right)_+^{5/2}.
\]
The total \(U+V\) divided by \(2c\) has the \(\operatorname{Beta}(2,3/2)\) law, seen from the length-biased row density \(x\sqrt{c-x/2}\); given the total, the split is uniform. This is a single-witness lifetime law. It does not assert that different intervals have independent starts or that the one-site loss marginal is Poisson.

At \(c=1\), chart sweeps for \(H=125,1000,8000,64000\) gave interval counts divided by \(H\) of 1.528, 1.404, 1.3634, 1.3468, approaching \(4/3\), and nonzero switch counts divided by \(H\) of 1.944, 2.271, 2.3889, 2.5179, approaching \(8/3\). The unpaired endpoint errors in these finite strips are included in the sweeps.
