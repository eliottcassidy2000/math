# Erdős #50: weighted Vitali deletion, with the rare prefix left intact

This follows the [small-prime profile theorem](erdos50_nested_small_prime_budget_20261208.md) for [Erdős #50](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/50.lean). It gives an actual \(o(h)\) bound on selected pieces of the weighted landing mass, and a matching obstruction to deriving the full bound from positivity, translated-interval overlap and a flat tangent alone. The whole problem remains open.

Let \(Y=\sum a_pB_p\), \(a_p=-\log(1-1/p)\), with the original independent selection probabilities \(1/p\). Use \(\mathcal A_h=\{Y\in t+hI\}\) for fixed bounded I, \(L=\log(1/h)\), and let E be *any* event determined by primes through \(y<P\), including the entire forced rare prefix profile. It can vary with h.

## 1. Delete the marked prime without deleting the event

For \(P<p\le2P\), switching the bit from 1 to 0 gives the exact weighted identity
\[
 \Pr(\mathcal A_h,E,B_p=1)
 =\frac1{p-1}\Pr(Y\in t+hI-a_p,\ E,\ B_p=0).
\]
This retains E point for point; no assumption of conditional independence after landing is made. Thus the mass of landings in E with **any** selected prime in this shell is bounded by the integral against the *same* restricted measure \(\mu_E\) of the weighted overlap
\[
 x\ \longmapsto\ \sum_{P<p\le2P}\frac{[\,x\in t+hI-a_p\,]}{p-1}.
\]
For \(P\le h^{-\beta}\) with fixed \(\beta<1\), the support is in a one-sided annulus \(t-[c/P,C/P]\) (say c=1/4 and C=3 for small h). At each x, inverting the reciprocal-prime arc \(a_p\) places all its primes in an interval of length \(O_I(hP^2)\), since \(|da_p/dp|=1/[p(p-1)]\). Elementary counting for bounded lengths and [Brun–Titchmarsh](https://www.cambridge.org/core/journals/mathematika/article/abs/large-sieve/2B0269C6D6662EED351C6C06AA8D62ED) otherwise give
\[
 \Pr(\mathcal A_h,E,\exists p\in(P,2P]:B_p=1)
 \ll_I
 \left(\frac1P+\frac{hP}{\log(2+hP^2)}\right)
 \mu_E(t-[c/P,C/P]).
 \tag{1}
\]
For intervals shorter than the inter-center spacing the weighted multiplicity really is \(O(1/P)\): this is the disjoint Vitali regime. Beyond it one must charge the maximum **weighted** multiplicity, not count all translated windows as disjoint.

If the full CDF has finite derivative, let \(D_E(h,P)=P\mu_E(t-[c/P,C/P])\), which is uniformly \(O(1)\). For \(1/2<\alpha<\beta<1\), (1) on \(h^{-\alpha}\le P\le h^{-\beta}\) is
\[
 \Pr(\mathcal A_h,E,\exists p\in(P,2P]:B_p=1)
 \ll_{\alpha,\beta,I} \frac hL D_E(h,P).
 \tag{2}
\]
This works below the previous asymptotic short-interval prime threshold \(30/43\): it is an upper bound, not an extension of the marked Poisson limit. In particular if a set of allowed prime sizes in that power range is covered by **\(o(L)\) dyadic shells**, all rare-prefix landings marked by at least one such prime have mass \(o(h)\). Also for a fixed small log-exponent interval \([\alpha,\beta]\subset(1/2,1)\), summing (1) bounds its conditional activation probability by a constant times \(\log((2\beta-1)/(2\alpha-1))+o(1)\) under a positive slope, since \(\log(hP^2)=(2\log P/L-1)L\). This rules out atoms in the interior of that range for any subsequential marked-prime law and cannot be inferred from ordinary rarity of E.

## 2. A precise coarser-scale estimate that would force a contradiction

Let \(x=e^{-t}\) be a rational non-anchor, and take E to be the [forced prefix event](erdos50_nested_small_prime_budget_20261208.md), measurable through \(y=\exp(L^\theta)\) for any fixed \(0<\theta<1\). Under a hypothetical positive slope, \(\Pr(\mathcal A_h\setminus E)=o(h)\). Choose a fixed marked interval \(30/43<\alpha<\beta<1\). The [marked-prime theorem](pollock_erdos50_20261207/PRIME-STAR-TANGENTS.md) gives conditional probability \(1-\alpha/\beta>0\) of at least one selected prime in \((h^{-\alpha},h^{-\beta}]\). Removing the \(o(h)\) atypical landings does not change this asymptotic. Summing (2) then proves the **same-event propagation inequality**
\[
 \liminf_{h\downarrow0}\frac1L
 \sum_{\substack{P\ \mathrm{dyadic}\\(P,2P]\ \mathrm{meets}\ (h^{-\alpha},h^{-\beta}]}}
 D_E(h,P)>0.
\]
Endpoint shells can be discarded by (2). In particular this is a concrete sufficient contradiction target: prove a vanishing dyadic annulus average for this *same* small-prime event at even one marked power band. Comparing unconditional count probabilities, or replacing E at each scale by a fresh forced event, does not supply that estimate.

## 3. Why flatness plus Vitali packing cannot prove this last estimate by themselves

Here is a deterministic obstruction that also works for a **purely singular** non-atomic comparison measure. It is not a counterexample to Erdős #50; it does not have the prime-product law.

Fix \(1/2<\alpha<\beta<1\), take \(I=[-1/2,1/2]\), and choose a sparse sequence \(h_j\downarrow0\) so that the distance bands \([2h_j^\beta,h_j^\alpha/2]\) are disjoint. Work to the left of t, using distance \(r=t-x\). Partition small distances into dyadic annuli \([r,2r]\), and each annulus into \(m(r)\) equal cells, where \(m(r)\to\infty\) sufficiently slowly and \(m(r)\le\log(1/r)\). In every cell put its length as mass on a continuous singular bump supported inside it. Reflect the construction to the right and complete the measure away from t to a probability. The CDF derivative at t is 1: whole cells have exactly their length in mass, and the only possible boundary error at distance R is at most the length \(o(R)\) of its cell. A countable union of null bump supports gives pure singularity.

For annuli inside the j-th band, choose the bumps more carefully. Set \(P=1/r\). In the central half of each cell, take primes with \(a_p\) in that half. Uniformly for all cells there are \(\gg P/(m(r)\log P)\) such primes, if \(m(r)\) is chosen slowly enough. Indeed for each fixed subdivision size this follows by applying the PNT on a finite mesh with fixed relative lengths, then use a diagonal choice of the mesh size. The length \(h_j\) intervals centered at their \(a_p\)'s stay within the cell, since \(h_jP\,m(r)=o(1)\) uniformly in the band. The integral of the weighted overlap over the cell is at least \(c h_j/(m(r)\log P)\). Its average is therefore \(\gg h_j P/\log P\); choose an open subinterval of comparably high overlap and put the singular bump there. Such a subinterval exists since the finite overlap is piecewise constant. This preserves exactly the assigned cell masses and hence the flat derivative.

Consequently the integral of the weighted overlap on each chosen annulus is \(\gg h_j/\log P\). There are \(\asymp\log(1/h_j)\) such annuli with \(\log P\asymp\log(1/h_j)\). The summed weighted deletion bound is therefore **at least a constant times \(h_j\)**, even with a genuine flat derivative at t and a globally singular measure. This demonstrates that the \(O(h)\) order across a full power band is sharp for the method using only centered mass and overlap. What is still needed for #50 is an estimate using the arithmetic relation between the **deleted prime's reciprocal center** and the **weighted small-prime prefix event**. No submission was made.
