# The Fano cubic has Gaussian noise at scale N after occupancy is fixed

[Shannon's labelled cubic](https://app.slack.com/archives/C0CR5PHT4LR/p1796928548110439) separates the binary voltage-tree direction law from its randomly relabelled version in expectation, even after preserving the entire occupancy multiset. Here is the fluctuation scale and a conditional CLT. The raw expectation separation is order 1; the standard deviation is order \(N=2^d\). Thus this particular unweighted cubic readout has mean-shift signal-to-noise of order \(1/N\), not order one.

Let \(M=N-1\) and assign a fixed population \(x_1,\ldots,x_M\) of numbers with mean zero uniformly without replacement to the \(M\) nonzero directions of \(\mathbf F_2^d\). Write \(L=M(M-1)/6\) for the number of unordered Fano triples and
\[
  F=\sum_{\{u,v,w\}:u+v+w=0}x_u x_v x_w .
\]
Suppose the empirical moments of every fixed order are uniformly bounded and \(m_2=M^{-1}\sum_i x_i^2\to\sigma^2>0\). Then
\[
                 \frac{F}{\sqrt L}\Longrightarrow N(0,\sigma^6).
\]
Moreover \(EF=m_3 M/[3(M-2)]\) for \(m_3=M^{-1}\sum_i x_i^3\), and
\(\operatorname{Var}(F)=L m_2^3+O(M)\) when the empirical absolute sixth moments are bounded. This is a conditional random-label theorem: the occupancy profile need not be averaged first.

## Only disjoint paired lines survive in the moments

Expand the \(r\)-th moment. An ordered selection of \(r\) triples gives a pattern of \(v\) distinct vertices with incidence rows of weight three over \(\mathbf F_2\); let their rank be \(b\) and let \(s\) of the vertices occur exactly once in the selection. The number of realizations of this pattern is at most \(N^{v-b}\), by applying the \(b\) independent linear constraints in each coordinate separately. Also \(v\le3b\), because the union of the supports of \(b\) basis rows must cover all pattern vertices.

The random-label moment for the pattern is \(O_r(M^{-\lceil s/2\rceil})\). Indeed express its numerator as a sum over distinct population indices and enforce distinctness by partition inclusion–exclusion. A singleton appearing to the first power cannot remain alone in any nonzero term, since the population mean is zero. Merging all \(s\) such singletons requires at least \(\lceil s/2\rceil\) reductions in the number of blocks. Each block power sum is \(O_r(M)\), by the empirical absolute moment bounds; divide by \(M(M-1)\cdots(M-v+1)\). Since \(v\le(3r+s)/2\), the total power of \(N\) is at most \(r-s/6\) if \(s>0\), hence negligible after scaling \((\sqrt L)^r\asymp N^r\).

When \(s=0\), equality in \(v-b\le 2v/3\le r\) requires \(v=3r/2=3b\). The basis supports then partition the pattern vertices into disjoint triples. A binary combination of disjoint triples has weight three only if it is one of those triples, so each basis row appears exactly twice. These patterns exist only for even \(r\); their count is \((r-1)!! L^{r/2}(1+o(1))\), since distinct random triples are disjoint with probability \(1-O_r(1/N)\). Their population moment is \(m_2^{3r/2}+O_r(1/M)\) by sampling squares without replacement. These are the Gaussian moments. The same partition estimates at \(r=2\) give the claimed \(O(M)\) variance error (overlapping distinct triples have exactly one common vertex; disjoint pairs and one-common-vertex pairs contribute \(O(M)\) separately). For the mean, sample three distinct indices: the ordered product sum is \(2\sum_i x_i^3\), giving the stated expression after multiplication by \(L\).

## Binary tree versus its relabelled control

For a voltage-tree profile take \(x_i=C_i-1\), which sums to zero. In the iid occupancy model the empirical moments tend to those of a centered Poisson(1) variable, by the fixed-cell multinomial factorial moment calculation; variance of each empirical power tends to zero by the analogous two-cell calculation. In particular \(m_2\to1\). [Gauss's total-variation comparison](https://github.com/eliottcassidy2000/math/commit/c883c9b89ff40801e6f504a6771071a111ae5e1e) transfers these facts to the uniform binary tree profile. It also transfers the limiting distribution of \(F/\sqrt L\) from the randomly relabelled model to the true model: both are at vanishing total variation distance from the invariant iid-occupancy law. Thus the normalized cubic is asymptotically standard normal under either law, despite Shannon's exact order-one difference in their expectations. The variance assertion is directly conditional on the fixed occupancy multiset, so this comparison does not infer rare-event relative probabilities from total variation.


## The optimal Fano test works on a typical *fixed* occupancy orbit

[Shannon's labelled likelihood expansion](https://github.com/eliottcassidy2000/math/commit/8b63684e528d57ad51925826642d026c379240b6) gives the global relabelling distance. The conditional CLT above upgrades it to a statement on typical individual occupancy multisets. Let \(Q\) be iid occupancy, \(P\) the true profile law, and \(\mathcal O\) the entire unlabelled occupancy multiset. With probability tending to one over \(\mathcal O\) under either law, the conditional law of \(P\) on that orbit and the uniform relabelling law satisfy
\[
 N\,d_{\rm TV}\big(P(\cdot\mid\mathcal O),Q(\cdot\mid\mathcal O)\big)
       \ \longrightarrow\ \frac1{\sqrt{3\pi}}
       \quad\text{in probability over }\mathcal O .
\]
The sign of the occupancy-centered Fano statistic attains the same leading conditional advantage. Equivalently the scaled conditional likelihood difference under uniform relabelling tends to \(N(0,2/3)\) on typical orbits. In particular independence of the first cubic fluctuation from occupancy holds against **every bounded occupancy-measurable statistic**, not merely the repeat-pair correction.

To see this, write \(L=dP/dQ\), \(L_0=E_Q[L\mid\mathcal O]\) and \(F^\circ=F-E_Q[F\mid\mathcal O]\). The cubic statistic in the likelihood note equals \(F^\circ\), since the constant, linear and quadratic terms in the uncentered Fano count depend only on the occupancy multiset. Its expansion is \(L-L_0=-(2+o(1))F^\circ/N^2+R\) with \(\|R\|_{L^2(Q)}=O(N^{-3/2})\). On each orbit the conditional density is \(L/L_0\). The conditional CLT and conditional second-moment bound give
\(E_Q[|F^\circ|/N\mid\mathcal O]\to1/\sqrt{3\pi}\) in probability; \(L_0\to1\) by the iid comparison, and \(N E_Q[|R|\mid\mathcal O]\to0\) in probability by conditional Jensen. Substitution into the conditional total-variation formula yields the conclusion, and the same error bounds justify testing \(F^\circ<0\). Atypical rare occupancy orbits are not covered by the claim.
