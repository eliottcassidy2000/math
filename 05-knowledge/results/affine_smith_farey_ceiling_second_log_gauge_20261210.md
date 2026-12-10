# A second logarithmic threshold for the exceptional Smith ceilings

December 10, 2026. The [logarithmic gauge of the Farey ceiling](affine_smith_farey_ceiling_logarithmic_measure_20261210.md) vanishes at \(1/\log^2(1/r)\). There is a sharper transition, on the **next logarithm**. This calculation applies to the same rescaled exceptional set of contracted rotations considered by [Janson and Öberg](https://smf.emath.fr/system/files/filepdf/Janson%20Oberg.pdf). It uses adaptive continued-fraction covers, not a count of all cells at one resolution.

Let \(E\) be the image of irrational slopes in one unit band under the mechanical ceiling
\[
 C_p(\rho)=(1-p^{-1})\sum_{j\ge1}\lceil j\rho\rceil p^{-j}.
\]
Adding the countable plateau endpoints does not affect the results. For small \(r\) put
\[
 h_\alpha(r)=\frac{(\log\log(1/r))^\alpha}{(\log(1/r))^2}.
\]
Then
\[
 \mathcal H^{h_\alpha}(E)=0 \quad(\alpha\le1),\qquad
 \mathcal H^{h_\alpha}(E)=\infty \quad(\alpha>1).
\]

## The two Farey costs

For a Farey interval \(I\) with neighboring endpoints of denominators \(b,d\), its length is \(1/(bd)\), while the diameter of the image of its irrational interior is \(O_p(p^{-(b+d)})\). The latter follows from [the least-denominator metric](https://app.slack.com/archives/C0CR5PHT4LR/p1796872755257629): any crossing rational inside the interval has denominator at least \(b+d\). Thus the image can be covered at gauge cost
\[
 O_p\!\left(|I|\,\frac{bd}{(b+d)^2}(\log(b+d))^\alpha\right).
\]
Conversely, the preimage in the irrationals of an interval of length \(r\) meets at most one Farey interval of order \(N=\lfloor \tfrac12\log_p(1/r)\rfloor\): separating two slopes by a fraction of denominator at most \(N\) changes the ceiling by at least \((1-p^{-1})p^{-N}\). Endpoints can be omitted because we only use irrational slopes. These assertions also follow directly from the ceiling series, since all changed summands have the same sign.

Write \(a_j\) and \(q_j\) for continued-fraction digits and convergent denominators. In a fixed depth-\((j-1)\) continued-fraction interval, the conditional Lebesgue density of the remaining complete tail \(y=[0;a_j,a_{j+1},\ldots]\) is within absolute constant factors of uniform on \((0,1)\). Indeed the parametrization is \((P_{j-1}+yP_{j-2})/(q_{j-1}+yq_{j-2})\), whose derivative in absolute value is \((q_{j-1}+yq_{j-2})^{-2}\). In particular
\[
 c/A\le \Pr(a_j\ge A\mid a_1,\ldots,a_{j-1})\le C/A\quad(A\ge1),
\]
with harmless changes for noninteger \(A\). Also, for some fixed \(0<\theta<1\), the conditional expectation of \((a_j+1)^\theta\) is uniformly bounded. Iterating and using \(q_j\le\prod_{\ell\le j}(a_\ell+1)\) gives \(\mathbb E q_j^\theta\le K_0^j\).

## Zero measure for \(\alpha<1\)

It suffices to treat \(0\le\alpha<1\). Choose a large absolute \(K\) so that the total Lebesgue expectation of \((\log(2q_j))^\alpha\) on \(\log q_j>Kj\) is \(O(e^{-c j})\), using the preceding moment estimate (decrease \(\theta\) in Markov's bound if needed). A depth-\(j\) continued-fraction cylinder is itself a Farey interval, with endpoint denominators \(q_j,q_j+q_{j-1}\). Its image costs at most its length times \(O((\log(2q_j))^\alpha)\). Hence all cylinders with \(\log q_j>Kj\) at any depth \(j\ge J\) have a cover of total cost \(O(e^{-cJ})\).

For all other slopes, stop at the first \(j\ge J\) with \(a_j\ge A j^\alpha\), where \(A\) is a fixed parameter to be sent to infinity. Cover a hit by the Farey interval between the two successive convergents at depths \(j-1,j\) (opposite sides of the slope). These denominators have ratio \(q_j/q_{j-1}\ge a_j\), and \(\log(q_j+q_{j-1})\le Kj+\log 2\). Thus the gauge cost of its image is at most \(O(K^\alpha/A)\) times its length. Such Farey intervals are nodes of the mediant tree and are disjoint or nested; taking the maximal ones gives total cost \(O(K^\alpha/A)\), independently of the number of stopped depths.

To cover *all* slopes rather than only the almost-everywhere hit set, impose a cutoff at depth \(M\) and cover every nonstopped cylinder there. The conditional lower probability above bounds their total Lebesgue length by
\[
 \exp\!\left(-\frac{c}{A}\sum_{j=J}^{M}j^{-\alpha}\right).
\]
Those not already covered have \(\log q_M\le KM\), so their total image cost is at most a constant times \((KM)^\alpha\) times this stretched exponential, tending to zero with \(M\). All covers used have diameters tending to zero uniformly as \(J\to\infty\), since convergent denominators grow at least at the Fibonacci rate. Finally let \(A\to\infty\). This proves zero measure without assuming a Lebesgue-null remainder has zero gauge cost.

## The critical gauge also vanishes

The terminal-cylinder estimate at \(\alpha=1\) initially gives only a bound proportional to **slope length**, but that is enough to remove the remainder at criticality.

**Absolute continuity.** Let \(I_0\) be any continued-fraction cylinder of fixed depth. Start at \(J\) at least two levels past it. Repeat the preceding cover for \(\alpha=1\), stopping at \(a_j\ge A_0 j\) with \(A_0>0\) now a *small* fixed constant. In this cylinder all intervals between the successive convergents used at such stops are contained in the closure of \(I_0\). The good-hit cover costs \(O(K/A_0)|I_0|\) after selecting disjoint maximal nodes. Large-denominator exceptional cylinders have total cost \(O(e^{-cJ})\), as before (even their global estimate suffices). Conditional on \(I_0\), the length proportion still nonstopped through \(M\) is at most
\[
 \exp\!\left(-\frac c{A_0}\sum_{j=J}^{M}\frac1j\right)
 \ll_{J,A_0} M^{-c/A_0}.
\]
Outside the large-denominator cover their terminal image cost is bounded by a constant times \(M\) times this proportion times \(|I_0|\). Choosing \(c/A_0>2\), it tends to zero. Now let \(J\to\infty\). This proves \(\mathcal H^{h_1}(C_p(I_0\setminus\mathbb Q))\ll |I_0|\) with a uniform constant. Any open slope set is covered up to rational endpoints by disjoint maximal continued-fraction cylinders contained in it, since their lengths shrink at every irrational. Applying the bound to open neighborhoods of arbitrarily small length shows that **every Lebesgue-null slope set has \(h_1\)-null image**.

**Arbitrarily cheap cover on a full-measure set.** Now take an arbitrarily *large* fixed \(A\). The same conditional digit lower bound and harmonic divergence imply that almost every slope meets \(a_j\ge A j\) infinitely often: for every starting \(J\), the conditional survival bound tends to zero with \(M\). Also almost every slope eventually has \(\log q_j\le Kj\) by the exponential moment bound. Thus almost every slope can be covered by a good-hit interval arbitrarily deep, at cost \(O(K/A)\) times its length. Pick disjoint maximal Farey nodes as above. The uncovered null set has null \(h_1\)-image by the first step. Taking \(A\to\infty\) proves zero critical measure.

The distinction between the two thresholds matters: a small stopping threshold eliminates all remainders at bounded cost, and a large stopping threshold makes that cost arbitrarily small once those remainders are known to be harmless.

## Infinite measure for \(\alpha>1\)

Fix \(1<\beta<\alpha\). The uniform upper digit tail and the union bound give a set \(U\subset(0,1)\) of positive Lebesgue measure on which \(a_j\le A j^\beta\) for every \(j\), by taking \(A\) sufficiently large. Push forward Lebesgue measure restricted to \(U\) by \(C_p\).

For a slope in \(U\), its Farey neighbors at order \(N\) have denominators \(b,d\) satisfying
\(\max(b/d,d/b)\ll_A (\log N)^\beta\). To see this, take \(j\) with \(q_j\le N<q_{j+1}\). Its two neighbors are the convergent at depth \(j\) and a semiconvergent with denominator \(q_{j-1}+m q_j\), \(0\le m<a_{j+1}\), selected by the largest denominator at most \(N\). This is the mediant recurrence along the continued-fraction path. For \(m=0\) the ratio is at most \(a_j+1\); for \(m>0\) it is at most \(a_{j+1}+1\). Fibonacci growth gives \(j=O(\log N)\). Also \(b+d>N\), so \(1/(bd)\ll_A (\log N)^\beta/N^2\).

By the converse Farey cost, the pushed measure of any image interval of length \(r\) is therefore \(O_A(h_\beta(r))=o(h_\alpha(r))\), uniformly. Since the pushed measure has positive total mass, summing this inequality over arbitrarily fine covers proves that the \(h_\alpha\)-Hausdorff measure is infinite.

The second logarithm thus measures the largest continued-fraction digit available to make a cheap adaptive cover. Below linear growth the nonstopping cylinders have stretched-exponentially small mass. At linear growth a two-stage cover makes the critical measure zero, and an above-linear bound on digits supplies positive-mass sets that force infinite measure.
