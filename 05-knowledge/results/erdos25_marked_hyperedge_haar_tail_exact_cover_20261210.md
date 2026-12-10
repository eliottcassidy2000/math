# Erdős #25: bounded marked packets are controlled by their Haar tail

December 10, 2026. Extends [the mixed hub-and-edge budget](erdos25_rational_anchor_weighted_hub_cover_20261210.md) and [Euler's sharp graph-tail criterion](https://app.slack.com/archives/C0CR5PHT4LR/p1796905627332719). The replacement allows bounded hyperedges and retains the actual local root at each prime. It gives a deterministic density theorem under a Haar **witness-tail** condition, not a converse for unrestricted Erdős #25.

## Marked cylinder covering theorem

Use independent coordinates with discrete distributions. A packet \(E\) specifies one positive-probability symbol at each of at most \(k\) distinct coordinates, with at least one specified coordinate. Write \(a_E\) for its probability. A nonempty subpacket \(S\subseteq E\) specifies some of the very same symbols on a subset, and can cover every packet extending it, at cost \(a_S\). Define \(C\) to be the least total cost of a cover by such subpackets. Then, for a finite or countable family,
\[
 \frac{C}{C+D_kB_k}\ \le\ \Pr(\text{at least one packet is satisfied})\ \le\ \min(1,C),
 \qquad D_k=2^k-1,\quad B_k=\binom{k}{\lfloor k/2\rfloor}.
\]
The lower bound is read as 1 if \(C=\infty\). At \(k=2\) the denominator correction is 6, agreeing with the graph result. There is no independence assumption on whole packets.

For the finite proof, greedily allocate mass \(y_E\ge0\) to each packet until some nonempty subpacket \(S\subseteq E\) saturates its budget \(\sum_{E'\supseteq S}y_{E'}\le a_S\). This includes the individual cap for \(S=E\). In the end take the inclusion-minimal saturated subpackets. They cover everything; their restrictions inside any given packet form an antichain of nonempty subsets, with at most \(B_k\) elements. Therefore the cover costs at most \(B_kY\), where \(Y=\sum_Ey_E\), by summing the saturated budgets. The upper bound is the ordinary union bound.

For the lower bound use \(Z=\sum_E y_E\mathbf1_E/a_E\), of mean \(Y\). If two packets give different symbols on a shared coordinate, they cannot both occur and their covariance is nonpositive. If their common marks are compatible, their contribution per unit product of weights is \(1/a_{E\cap E'}-1\), with the empty product 1. This is bounded above by the sum of \(1/a_S\) over all nonempty common subpackets \(S\). Include the diagonal in the same calculation. Consequently
\[
 \operatorname{Var} Z\le
 \sum_S\frac{(\sum_{E\supset S}y_E)^2}{a_S}
 \le\sum_S\sum_{E\supset S}y_E\le D_kY ,
\]
where \(\supset\) here means containment allowing equality. Cauchy–Schwarz gives \(\Pr(Z>0)\ge Y/(Y+D_k)\). Since \(C\le B_kY\), the desired bound follows. In a countable family, exhaust by finite subfamilies. If their cover costs are uniformly bounded, a diagonal subsequence of indicator vectors of covers yields a cover of the whole family with at most that cost: every packet has finitely many candidate subpackets, and weighted cost is lower semicontinuous. This shows that the finite costs converge to the full infimum and proves the inequality in general.

In particular on a countable coordinate set with finitely many symbols at each coordinate, the tails outside an increasing finite bank have arbitrarily cheap subpacket covers **iff** almost surely only finitely many distinct packets are satisfied. There are only finitely many possible packets inside each bank, so the decreasing union-tail events converge to “infinitely many.” The bounded arity is essential to this proof.

## Apply to activated congruences

Take the hypotheses on finitely many rational anchors, the fixed polynomial \(P\), and deep exceptions from the [rational-anchor theorem](erdos25_rational_anchor_polynomial_exceptions_erdos_20261210.md). Replace the restriction on first-power exceptions by the following:

* outside a fixed bank, every nonordinary first-power prime of a rule belongs to a witness packet of at most \(k\) distinct nonordinary first-power primes dividing that modulus;
* each packet is marked by the actual rule residue at those primes (a root of \(P\)), and the collection of distinct marked witness packets has almost surely only finitely many satisfied members under profinite Haar.

Then the activated union has logarithmic density equal to its unactivated Haar mass. Indeed the first condition means any hit from a rule with an outside-bank exception satisfies one of the marked packets in the tail. Apply the covering theorem to uniform residues at the primes. Subpacket \(S\) is one CRT class modulo \(D=\prod_{p\in S}p\), of exact Haar probability \(1/D\). That charge is valid for the integer model too: a rule furnishing the packet cannot activate below its original modulus, which is at least \(D\). The class's normalized logarithmic mass for \(n\ge D\) is \(O(1/D)\) uniformly in the upper limit, by complete blocks of length \(D\). Thus arbitrarily cheap Haar-tail covers yield arbitrarily small **uniform** log-mass trimming. This step needs actual root labels; we have not compared time-dependent integer divisibility with independent random events beyond this charge. The inherited deep-exception trimming and the faithful finite-bank anchor/quotient tags finish exactly as in the earlier theorem, with the original activation retained.

## Proper faces are genuinely needed

For \(k=3\), consider pairwise disjoint finite stars of triples \(E_{j,r}=\{p_j,q_j,r\}\), with two hubs and many distinct leaves per block. Reserve three disjoint prime lists each with divergent reciprocal sum (for instance interlace primes into three lists), two for hubs and one for leaves. Select finitely many unused leaves \(r\) in block \(j\) so \(\sum_r 1/r\ge p_jq_j\). Such blocks are locally finite and \(\sum_j1/(p_jq_j)<\infty\), by Cauchy–Schwarz and the convergence of the reciprocal squares. Charging the proper two-hub subpacket therefore makes the tail cheap.

No scheme restricted to vertices and full triples has a finite tail cost. In block \(j\), a selected hub already costs at least \(1/\max(p_j,q_j)\); if neither hub is selected, each triple has a private leaf and must be charged on that leaf or as a whole, of total cost at least 1. Arrange the hubs as the first two primes of each consecutive triple of primes, so the sum of their reciprocal minima still diverges. One may realize three distinct marked roots by prescribing \(0,1,3\) at the two hubs and leaf, taking \(P(X)=X(X-1)(X-3)\) and common anchor \(n-2\), with all primes at least five. Thus restoring the proper face charge, rather than tuning the old vertex/edge constants, adds actual deterministic families of rules.
