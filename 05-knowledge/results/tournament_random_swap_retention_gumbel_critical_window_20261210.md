# The swap-lattice critical window is governed by the minimum degree

The [ten-label repair](tournament_random_swap_exact_half_threshold_20261210.md) closes the threshold for fixed retention probabilities. Its pattern-selection step can be made uniform on *logarithmic* pools rather than linear pools, sharp enough to reach the full extreme-degree window. In particular on the tight even board \(n=2r\) the lattice recovers with a Gumbel probability, not just a step at \(p=1/2\).

Fix \(x\in\mathbb R\) and set
\[
 u_n=\sqrt{2\log n}
       -\frac{\log\log n+\log(4\pi)}{2\sqrt{2\log n}},
 \qquad
 p_n=\tfrac12+\frac{u_n+x/\sqrt{2\log n}}{2\sqrt n}.
\]
For the allowed graph \(G(n,p_n)\),
\[
 \Pr\{D_r(G)=D_r\}\longrightarrow \exp(-e^{-x}).
\]
In fact the recovery event and the event \(\delta_{\min}(G)\ge r\) have symmetric difference of probability \(o(1)\) in this window. Thus there is no additional linear-combination obstruction with positive limiting probability once the degree obstruction has disappeared.

## A uniform logarithmic-pool repair

For all \(p\) bounded below by a fixed positive constant, take \(m=\lceil C\log n\rceil\) for large enough \(C\). With high probability any two disjoint pools of \(m\) disjoint vertex pairs have two pairs from each with every edge between distinct pairs present. Also any one pool of \(m\) contains two pairs with all cross-edges present.

For fixed pools the pair-pair completeness graph has independent edge indicators with success probability \(p^4\). There are \(\binom m2^2\) candidate \(2+2\) complete four-sets, and each pair-pair edge occurs in \(O(m^2)\). Greedy packing gives at least \(c m^2\) candidates with disjoint edge sets, so the failure probability is \(\exp(-c_p m^2)\). For a single pool use \(\binom m2\) independent edges. Crucially, the union bound counts **only the chosen pools**, not the full matching they came from: at most \(n^{4m}\) possible two-pool lists. This is beaten by the quadratic exponential for \(C\) large.

On this event, if the minimum degree is at least \(r+10m\), every target matching is integrally repairable. For a chosen forbidden pair, the two peripheral-pair surpluses from the previous proof are each at least \(10m\). Throwing away all nine types used fewer than \(m\) times leaves both surpluses positive. The remaining types therefore supply one of the same six- or ten-label stencils, from pools of size at least \(m\), and the logarithmic-pool event supplies the cross-edges. Each rewrite reduces the number of forbidden pairs. Conversely a vertex of degree below \(r\) rules out a cross-matching coordinate as in the fixed-\(p\) proof. We have the probability squeeze between minimum degrees \(r\) and \(r+10m\), up to \(o(1)\).

## Same extreme law at both degree cutoffs

This is the classical extreme-degree mechanism of [Bollobás, Degree sequences of random graphs](https://www.sciencedirect.com/science/article/pii/0012365X81902533); the moving parameter and the harmless logarithmic shifts can be handled directly. If \(D\sim\operatorname{Bin}(n-1,p_n)\), then uniformly for \(b=O(\log n)\),
\[
 n\,\Pr(D\le r-1+b)\longrightarrow e^{-x}.
\]
The standardized gap between mean and cutoff equals \(u_n+x/\sqrt{2\log n}+O(\log n/\sqrt n)\). The binomial lower tail is relatively asymptotic to the corresponding normal tail here: Stirling gives the uniform local normal approximation for standardized displacements up to \(3\sqrt{\log n}\), the lattice sum is a normal-tail Riemann sum with relative error \(o(1)\), and Chernoff's bound beyond that window is \(o(1/n)\). Mills' ratio at the displayed level gives \(n\overline\Phi(u_n+x/\sqrt{2\log n})\to e^{-x}\); the \(O(\log n/\sqrt n)\) shift changes this by \(1+o(1)\). The argument is unchanged after removing a fixed number of trials and shifting the cutoff by a bounded number.

For \(\ell\) fixed vertices, condition on their internal edges. Their remaining incident edge sets are disjoint, so the outer degrees are independent \(\operatorname{Bin}(n-\ell,p_n)\) variables. The internal edges change the cutoffs only by \(O(\ell)\). The joint probability of \(\ell\) low-degree vertices is then \((1+o(1))(e^{-x}/n)^\ell\) by the uniform estimate. Factorial moments show that the number of low vertices tends to a Poisson variable of mean \(e^{-x}\). Thus both lower cutoffs in the squeeze give probability \(\exp(-e^{-x})\) of no low vertex. Alternatively, the expected number of vertices in the interval of \(10m\) degrees between the two cutoffs is \(o(1)\) by subtracting the two estimates. This proves both the Gumbel recovery law and the asymptotic equality of events.
