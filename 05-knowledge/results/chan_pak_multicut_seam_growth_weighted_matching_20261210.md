# Several tournament cuts: a weighted matching controls simultaneous padding

December 10, 2026. Extend [the one-cut growth theorem](chan_pak_seam_matching_exact_growth_and_binary_classification_20261210.md) to ordered nonempty blocks \(V_1,\dots,V_d\), with every interblock edge forward except prescribed reverse arcs. Place \(m_i\) transitive new vertices in cut \(i\), between \(V_i,V_{i+1}\). All new edges are oriented by that order relative to blocks and other padding groups.

Let \(\mathcal F\) be the family of subsets of reverse arcs with at most one incoming and at most one outgoing arc at each vertex. View each vertex twice, as emitter and receiver: this is the family of bipartite matchings in the split reverse board. An arc from block \(b\) to block \(a<b\) crosses cuts \(a,\dots,b-1\). For \(F\in\mathcal F\), let \(k_i(F)\) count its arcs through cut \(i\). For any fixed real \(\lambda_i>0\), and \(m_i=\lfloor\lambda_i m\rfloor\), the padded tournament satisfies
\[
\lim_{m\to\infty}\frac1m\log H
=\max_{F\in\mathcal F}\sum_{i=1}^{d-1}\lambda_i\log(1+k_i(F)).
\]
In fact the cut maxima **are all simultaneously attained**. Writing \(r_i\) for the matching number of the reverse arcs crossing cut \(i\), the limit is \(\sum_i\lambda_i\log(1+r_i)\). A single ordinary maximum-weight bipartite matching, with arc weight its block span, is enough.

**Exact register.** Allow an auxiliary Hamilton word on the old vertices to use forward transitions opposite reverse arcs (ghost contacts). Its internal block edges must be legal, as must every backward transition. Cut \(i\) has exactly \(k_i+1\) insertion slots, by projecting the word onto the two sides of that cut as in the one-cut proof. Any slot of cut \(i\) is a gap whose left endpoint is at most block \(i\) and right endpoint above \(i\), with the obvious conventions at the ends. One gap may host several cuts, in forced increasing order. Each ghost contact must be bridged by a nonempty insertion at *some* cut it crosses. If \(G\) is the set of ghost contacts, the contribution of one auxiliary word is
\[
\sum_{S\subset G}(-1)^{|S|}
\prod_i(1+k_i-c_i(S))^{m_i},
\]
where \(c_i(S)\) counts contacts of \(S\) crossing cut \(i\). The upper bound follows by allowing the ghosts. If all slots are filled, every ghost is bridged; excluding assignments missing a slot costs at most a relative \(\sum_i(k_i+1)(1-1/(k_i+1))^{m_i}\), which tends to zero. Consequently the exponential rate of the total, a positive sum over finitely many words, is the maximal leading rate of an auxiliary word.

**Every split-board matching is realizable in an auxiliary word.** Its components are directed decreasing paths (or isolated vertices), since the block order prevents cycles. List the nontrivial paths by increasing block of their initial vertex. In each block of initial vertices, list all the nontrivial paths first, then take one Hamilton path of the isolated vertices in that block if nonempty. Two successive nontrivial paths starting in one block are joined by a forward gap, because the previous one ends strictly below that block. The same reasoning gives forward gaps into the isolated tail, and to all later initial blocks. Ghost gaps are permitted. This produces exactly the specified reverse transitions and proves the rate formula.

The formulas are about a fixed ordered modular gluing. They do not bound all tournament Hamilton-path spectra.

## The simultaneous-maximality theorem

Take two split-board matchings \(F,F'\). Their symmetric difference is a disjoint union of alternating cycles and paths. At cut \(i\), the contribution of a matching is **the number of its matched tails strictly above \(i\), minus the number of its matched heads strictly above \(i\)**: each reversed arc is the difference of these two indicators.

An alternating cycle changes neither set of matched vertices and therefore changes no cut count. An alternating path has only two endpoints whose status can change. For even path length, these belong to the same bank (two tails or two heads); one endpoint is gained and the other lost. For odd length, they belong to opposite banks and both are gained or both are lost. In either case the vector of changes is, up to a single sign, the indicator of the interval of cuts between the two endpoint blocks. Its sign cannot change with the cut.

Thus on each alternating component choose the orientation whose cut profile dominates the other. Combining these choices produces a split-board matching whose profile dominates **both** original profiles. Iterating on single-cut maximizers produces the simultaneous maximum \((r_1,\ldots,r_{d-1})\). Equivalently, a matching maximizing total span already has that profile: the sum of the cut counts is total span and each cut count is bounded by \(r_i\).

This strengthens the all-active-cut binary lower bound from the Slack discussion: it saturates *every* higher matching number too. In the multivariate exponential polynomial the coefficient of \(\prod_i (1+r_i)^{m_i}\) is exactly the positive number of auxiliary words with that profile. An inclusion–exclusion correction for any nonempty ghost-contact subset decreases at least one coordinate, so it cannot cancel the top term. This explains why the distinct cuts cannot be tuned as additive parameters even when their reversed arcs share endpoints.
