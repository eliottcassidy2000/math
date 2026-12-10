# Paley sign cycles and Legendre trace blocks for arbitrary Möbius charts

December 10, 2026. Extends [shifted Paley/Legendre trace independence](paley_legendre_marked_joint_trace_independence_20261210.md) to arbitrary placements of the three punctures. The mark equations live on a graph, whereas the trace dependence lives on the set of distinct triples. These two quotients need not have remotely the same size.

Let \(p\) be odd, \(B_1,\ldots,B_m\) ordered triples of distinct points of \(\mathbf P^1(\mathbf F_p)\), and \(g_i\) the unique Möbius map taking the ordered triple to \(0,1,\infty\). Sample \(t\) outside their union \(B\), also omitting \(\infty\) if needed. In each chart ask for the signs \(\chi(g_i(t)),\chi(1-g_i(t))\), and read the normalized trace of \(y^2=x(x-1)(x-g_i(t))\). Here all statements are for good odd characteristics and use no asymptotic independence assumption on the signs.

## The sign space is a graph cut space

Write \(\ell_a(t)=t-a\) for finite \(a\), and \(\ell_\infty=1\). For an ordered triple \((a,b,c)\), there are nonzero field constants \(C_i,D_i\) with
\[
 g_i=C_i\ell_a/\ell_c,\qquad 1-g_i=D_i\ell_b/\ell_c .
\]
Remove the constant signs from the two prescribed signs, and regard them as marks on edges \(ac\) and \(bc\), respectively. This gives a graph \(\Gamma\) on \(B\), with repeated edges allowed. Call the adjusted mark compatible if its product on each graph cycle is \(+1\), including length-two cycles of parallel edges. This is exactly the condition for an assignment of vertex signs to produce the marks as products. A spanning forest gives \(d=|B|-c(\Gamma)\) independent marks. If \(B\) omits infinity the absolute vertex sign in each component is immaterial; if it includes infinity, pick its vertex sign to be \(+1\) in that component.

Every nonempty product of the forest-edge functions has a nonzero parity divisor. Indeed, a nonempty forest subgraph has a leaf with odd degree, and it has an even number of odd-degree vertices in each component. In particular at least one odd vertex is finite. Expanding the indicator of the forest pattern into Kummer characters and applying the tame curve trace estimate gives
\[
 \#\{t\text{ matching}\}=2^{-d}p+O((|B|+1)\sqrt p)
\]
for compatible marks. Incompatible prescriptions have no matches. The bound is uniform in all point positions. This proves that these graph equations are the only restrictions in the fixed-size large-\(p\) regime.

## Distinct triples give independent traces; a repeated triple is just one trace

Group the charts by their unordered puncture sets. In one group the parameters differ by the six anharmonic transforms. Start with the roots \(0,1,\lambda\) of a chosen representative. For any ordering \((r_0,r_1,r_2)\), the coordinate substitution \(x=r_0+(r_1-r_0)X\) replaces \(\lambda\) by \((r_2-r_0)/(r_1-r_0)\). The normalized traces of these two Legendre parameters differ by the exact quadratic sign \(\chi(r_1-r_0)\): the three factors in the equation for \(y^2\) supply \((r_1-r_0)^3\). The possible factors are \(\pm1,\pm\lambda,\pm(1-\lambda)\), so the sign is determined by the chart marks and the known \(\chi(-1)\). No trace dimension is gained by reordering a triple.

For two different puncture sets there is a point in their symmetric difference. The two rank-two sheaves cannot be geometrically projectively isomorphic, since the Legendre projective local monodromy is nontrivial unipotent at all three punctures, whereas the other sheaf is unramified at that point. This uses the tame Legendre monodromy in [Katz, Convolution and Equidistribution](https://web.math.princeton.edu/~nmk/mellin324book.pdf#page=75), together with its invariance under a Möbius pullback. The [Goursat–Kolchin–Ribet criterion](https://arxiv.org/abs/1405.2293) therefore gives joint connected geometric group \(\mathrm{SL}_2^r\) for \(r\) distinct sets. A nontrivial mixed product of symmetric powers has no invariant subspace after any forest Kummer twist. Compactly supported Euler characteristic on the punctured line and Deligne yield the uniform conditional moment error
\[
 O\!\left((|B|+1)2^d p^{-1/2}\prod_{j=1}^r(k_j+1)\right)
\]
for nonzero multi-degree \((k_j)\), provided \((|B|+1)2^d=o(\sqrt p)\). Thus for fixed \(r\) the \(r\) representatives converge to independent Sato–Tate under every compatible mark. The full chart law is their image under the now-fixed signs and coordinate repetitions. In particular the same multiset of edge marks can contain many non-redundant continuous operators.

Take all triples from an \(m\)-point set, one ordering each. The mark graph is connected: any two vertices appearing in a common triple are connected by its two edges, whether or not their joining edge was used. Thus the entire bank has only \(m-1\) sign bits but \(\binom m3\) independent limiting trace coordinates. For \(m=4\) this is already three bits and four distinct full traces. No extra independent trace appears from adding all five remaining orderings of each of the four triples.

## A growing family: simultaneous prescribed windows

There is also a uniform existence law. Fix \(\delta,\epsilon>0\), with \(\epsilon<1/2\). If
\[
 r\le (1/2-\epsilon)\frac{\log p}{\log\log p},
\]
then for every sufficiently large \(p\), every compatible mark and every choice of \(r\) trace intervals of Sato–Tate mass at least \(\delta\), there is a *single* matching \(t\) hitting all the intervals on the representative charts. Intervals on the other orderings may be included by intersecting their signed pullbacks, as long as the resulting representative intervals still have mass at least \(\delta\).

Here are uniform polynomial approximants for the proof. Map the trace interval into \(x=(1+\tau)/2\in[0,1]\). Trim a layer of fixed width \(\eta>0\) from its ends, chosen small in terms of \(\delta\) so that trimming twice still leaves Sato–Tate mass at least \(\delta/2\) (the measure has bounded density in \(x\)). Let \(F(x)\) be the probability that a binomial sample proportion with \(K\) trials at parameter \(x\) falls in the once-trimmed interval. Then \(0\le F\le1\); it is at most \(2e^{-2K\eta^2}\) outside the original interval and at least \(1-2e^{-2K\eta^2}\) on the twice-trimmed interval, by the elementary bounded-Bernoulli exponential tail. As a function of \(x\) it has total variation at most two: its derivative is \(K\) times the difference of the two endpoint binomial masses with \(K-1\) trials, whose ratio is monotone (and an absent endpoint gives zero). Hence \(F((1+\cos\theta)/2)\) is a cosine polynomial of degree \(K\) with coefficients \(O(1/k)\) in positive degree, uniformly, by integration by parts in \(\theta\).

Take \(K=C_\delta r\) rounded up, sufficiently large so the off-interval bound is less than \((\delta/4)^r/4\). Under independent Sato–Tate the product \(\prod F_i\) has expectation at least \((\delta/4)^r\). Under the prescribed marks its expectation differs by at most
\[
 O\!\left((|B|+1)2^d\, p^{-1/2}(C K)^r\right)
\]
for an absolute constant \(C\). Indeed express each \(\cos(k\theta)\) as \((U_k-U_{k-2})/2\) for \(k\ge2\), with the first two modes direct, and use the \(O(k^{-1})\) coefficients against the rank factor in the moment bound. Here \(|B|\le3r,\ d\le2r\), since repetitions of orderings add no new edge space beyond the two edges spanning each triple. The displayed error is \(o((\delta/4)^r)\) in the stated range, as \(r\log r\le(1/2-\epsilon+o(1))\log p\). If no \(t\) hit all intervals, the product of the \(F_i\) would be bounded everywhere by its off-interval bound, contradicting the mean. This is existence in growing dimension, not a claim of uniform relative box discrepancy in that whole range.
