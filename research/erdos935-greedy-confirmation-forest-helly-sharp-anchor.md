# Greedy-path Helly lowers the common-anchor threshold to r>b

This sharpens [Euler's all-spares common-anchor theorem](https://github.com/eliottcassidy2000/math/commit/db9851c13f6d86636d38b9f6a84911560aa32b45), which used the sufficient bound \(r>b^2\) on the basis of an arbitrary choice of witnesses. For a fixed pulse schedule with \(k=r+b\) physical probes and \(r\ge2\) required separated hits, the exact fixed coefficient for **every \(b<r\)** is zero for \(L<h=(r-1)\delta\), and otherwise
\[
 e^{-h}\left[1+\min\!\left(b,\left\lfloor\frac{L-h}{\delta}\right\rfloor\right)(1-e^{-\delta})\right].
\]
In particular three spares work for every \(r\ge4\), not just \(r\ge10\). The threshold on the common-physical-probe method is sharp.

## Put the witnesses in a single forest

Label the physical probes in time order (ties can use any fixed index order). Write \(g(i)\) for the first later probe at distance at least \(\delta\), if there is one. Greedy iteration produces the earliest feasible end of any separated \(r\)-chain starting at \(i\): induction applies because the first-eligible successor is weakly increasing in its starting index, with a missing value treated as infinity. Every inclusion-minimal successful interval can thus be witnessed by a greedy chain. Even if the original witness had a different last index at the same time, the greedy witness has the identical physical time span.

The directed graph \(i\mapsto g(i)\) is acyclic, since indices strictly increase, and its underlying undirected graph is a forest: the smallest index on a putative undirected cycle would have two outgoing edges on that cycle. Each chosen greedy chain is a directed path toward the root of its tree.

If \(k<2r\), any two length-\(r\) vertex sets of these paths share a physical index. They therefore lie in the same rooted tree. Choose the path whose terminal vertex \(v\) has greatest depth from that tree's root. Any other chosen path intersects the chosen path at some \(w\). Its terminal and \(v\) are both ancestors of \(w\). By maximal depth, the other terminal is \(v\) or lies above it. Hence the other path contains \(v\). This is the subtree Helly argument specialized to the greedy confirmation forest; no arbitrary choices of interior witnesses are needed.

Now use the common-anchor tightening: when a path has \(v\) in position \(i\) (starting at 0), shrink its span to \([t_v-i\delta,t_v+(r-1-i)\delta]\). The interval only shrinks, so its covering event only grows. Counts of probes preceding the same \(v\) differ by at most \(b\) between paths. The extreme tightened windows fit in the horizon so their index span is at most \(\lfloor (L-h)/\delta\rfloor\). Fill the intervening grid indices for the upper bound. With \(m\) grid steps the union coefficient is \(e^{-h}[1+m(1-e^{-\delta})]\): add window coefficients and subtract adjacent hull coefficients. A physical grid of \(r+m\le k\) probes supplies equality.

## Sharp boundary and an actual failure of the grid formula

At \(k=2r\), two separated blocks of \(r\) equally spaced probes of internal spacing \(\delta\) give two minimal confirmation windows on disjoint physical probe sets. This makes a universal common anchor impossible. Write \(s=e^{-\delta}\). At horizon \(L\ge(2r-1)\delta\), put the first block at the left endpoint and the second at the right endpoint, so their internal window lengths are both \(h\). Their union coefficient alone is \(2s^{r-1}-e^{-L}\). If \(s>1-1/r\), this exceeds the filled single-grid coefficient \(s^{r-1}[1+r(1-s)]\) for all sufficiently large \(L\). Thus the boundary is not just a failure of this proof; there is a range where the grid formula itself fails. This lower bound need not be the true optimum at \(k=2r\).

This turns the [first-hit path distinction](https://github.com/eliottcassidy2000/math/commit/03e37b81aba9a4fe70af5ce2fb12328fa9e95e42) into an actual common-vertex theorem. Compare the [fixed-short-cycle interface](https://github.com/eliottcassidy2000/math/blob/d04e2df7303383763f10870c42d265967b770203/05-knowledge/results/chanpak_vitali_short_fiber_capacity_20261209.md), where arbitrary witnesses can lose the gluing point, and the [wired tensor single-cycle test](https://github.com/eliottcassidy2000/math/commit/330c78fad82890eb3f2026e0e567236eaae27b73), which indicates exactly why a forest is more useful than an arbitrary compatibility graph. The pulse result is not a pointwise prime theorem.
