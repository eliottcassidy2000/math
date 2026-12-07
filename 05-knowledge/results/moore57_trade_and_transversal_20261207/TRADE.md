# Degree 57 Moore trades: 1,665 changed leaves, and the exact first edit distance

**Scope.** These statements compare two hypothetical completions of the **same labelled radius-two scaffold**. No such graph is asserted to exist. They strengthen the earlier [30-branch separation and 786-leaf bound](../micro_macro_descent_atlas_20261205/MOORE57-TWO-COMPLETIONS-AND-SPHERICAL-BOUND.md). The general existence question is [open](https://arxiv.org/abs/2210.09577). Use only the Moore route identity and the Hoffman bound \(\alpha\le400\); no automorphism claim is used.

## 1. The unused third side of the local trade

Let \(G,H\) be distinct completions. At the leaves the scaffold prescribes 57 branches of size 56 and a reciprocal perfect matching between any two. Let \(W\) be the set of leaves incident to a changed edge, let \(m=|W|\), let \(b\) be the number of touched branches and \(u=57-b\). For a changed leaf \(x\), let \(R_x\) be its removed neighbors and \(S_x\) its added neighbors and write \(d_x=|R_x|=|S_x|\). Both sets have one leaf in the very same set of \(d_x\) branches. Every outside vertex \(z\notin W\) sees equally many leaves in \(R_x,S_x\): apply the common-neighbor equation at \(x,z\) and subtract the unchanged first-edge terms. For an exterior leaf \(z\), it sees at most one from either set, by the no-square rule in the corresponding graph.

Each untouched branch yields a perfect matching of \(R_x\) to \(S_x\) by shared midpoint leaves of that branch. These matchings are pairwise disjoint, since two fixed midpoints would give a square; each avoids pairing leaves from the same branch, since those already share their parent. This recovers \(d_x\ge u+1\) and \(b\ge30\). **When \(d_x=u+1\), these matchings use every pair of leaves whose branches differ.** Consequently neither an old nor a new neighbor of \(x\) can have a contact with an unchanged leaf in a touched branch. Such a contact would need its partner with the same midpoint, but the same-branch pairs are forbidden and all other pairs have been used. In particular all \(d_x\) old and all \(d_x\) new neighbors are *full*: their original degree within \(W\) is \(b-1\). This conclusion uses the third, unchanged part of the scaffold, not just the red/blue changed edges.

## 2. Count every unchanged outside route as well

For \(w\in W\), let \(r_w\) be its \(G[W]\)-degree, and for \(z\notin W\) let \(d_W(z)\) count its \(W\)-neighbors. The number of ordered pairs of distinct leaves in \(W\) satisfies the exact identity
\[
m(m-1)=\sum_{w\in W}r_w^2+\sum_{z\notin W} d_W(z)(d_W(z)-1).
\tag{1}
\]
Indeed, direct and two-step paths inside \(W\) contribute \(r_w+r_w(r_w-1)\) per \(w\) after summing; each other pair has a unique exterior midpoint. Partition exterior vertices into the \(u\) untouched branches, the untouched leaves in the \(b\) touched branches, and the \(b\) branch heads. Each untouched branch sees \(m\) contacts into \(W\). The touched-branch exterior leaves see a total \((b-1)m-\sum_w r_w\); the branch heads see \(m\).

For the minimum \(b=30\), \(28\le d_w\le r_w\le29\). Write \(k=\#\{w:r_w=29\}\), so \(m-k\) leaves are nonfull. Every old neighbor in \(W\) of a nonfull leaf is removed and full, by Section 1. Hence the nonfull leaves form a genuine independent set of \(G\), not just a set independent in an auxiliary relaxation. The original Moore spectrum \(57,7,-8\) gives Hoffman \(\alpha(G)\le3250\cdot8/65=400\). Also every red neighbor of a nonfull leaf has \(d_w=29\): otherwise its own min-degree trade would require that nonfull leaf to be full. Thus the number \(\ell\) of sites with \(d_w=29\) is at least \(\lceil28(m-k)/29\rceil\).

For nonnegative integer \(s\) and \(n>0\), define \(F(s,n)\) to be the least sum of \(z(z-1)\) over \(n\) nonnegative integer entries totaling \(s\). If \(s=nq+r\), the value is \(nq(q-1)+2qr\) by balancing. Take \(F(0,0)=0\) and \(F(s,0)=+\infty\) for \(s>0\). Equation (1) yields
\[
m(m-1)\ge784m+57k+27F(m,56)+F(m-k,1680-m)+F(m,30)
\tag{2}
\]
with \(m-k\le400,\ k\ge\lceil28m/57\rceil\). The second inequality counts removed edges from nonfull to full vertices, using the degree ceiling 29 on the full side. Checking these integer bounds gives
\[
\boxed{m\ge1665,\qquad |E(G)\setminus E(H)|\ge23494\quad (b=30).}
\]
For the edge bound use \(2|E(G)\setminus E(H)|=28m+\ell\). The displayed figures are lower bounds, not a witness or a claim that equality can occur. The [replay](replay.js) checks the entire two-variable integer relaxation, which is separate from any graph search.

## 3. Globally the smallest trade is just a relabelling; 113 is impossible

Let \(D=|E(G)\setminus E(H)|\). If \(b\le55\), each touched branch has at least two changed leaves (a nontrivial matching permutation moves at least two labels) and \(d_x\ge58-b\), so \(D\ge b(58-b)>113\). If \(b=57\) and every \(d_x\ge2\), then \(m\ge114\) and \(D\ge114\). If \(b=56\) and \(D\le113\), then \(112\le m\le113\), and at most two sites have \(d_x>2\), with summed removed degree at most six. Every nonfull site must use only these high-change neighbors by the minimum-change pairing lemma. Thus at most three sites are nonfull and the others have original \(W\)-degree 55. Then \(\sum r_w^2>m(m-1)\) contradicts (1).

It remains that some \(x\) has \(d_x=1\), which requires \(b=57\). Its old and new neighbors \(y,y'\) are distinct sites of the same branch, both full by Section 1. Their 56-leaf neighborhoods \(X,Y\) are disjoint, since they already have a common branch head. These neighborhoods lie in \(W\) and do not contain either center. So \(m\ge114\).

Let \(k\) be the total number of full sites and \(a\) the number of full sites having \(d_x=1\). Every leaf of changed degree one has a full old neighbor, so the edges incident to changed-degree-one vertices number at least \(n_1-a/2\), where \(n_1\) counts such vertices. Each nonfull site of changed degree at least two has no such edge, and contributes at least two to the remaining degree sum. Therefore \(D\ge m-k+a/2\). If \(D\le113\), \(m\le226\) from the changed degree sum. Five full leaves would have union of old leaf neighborhoods of size at least \(5\cdot56-10=270\) by pair overlaps at most one. So \(k\le4\), then \(m\le117\); now three full leaves would require union size at least \(168-3=165\). Hence \(k=2\) (exactly \(y,y'\)), \(m\in\{114,115\}\), and \(D\ge112\).

* If \(m=114\), \(W=\{y,y'\}\cup X\cup Y\). The old graph on \(X\cup Y\) is a matching or submatching between the sides, by girth. A degree-one change at a nonfull site removes its old center edge (it must go to a full site), and a larger change removes both that edge and its possible cross edge. Thus all 112 center edges are removed. In the new graph the centers must exchange the two neighborhood sets, since all their old center contacts were removed, they have no exterior contacts, and each needs 56 neighbors. If \(D=112\), this is precisely the label transposition of \(y,y'\); conversely that transposition gives \(D=112\) in any completed graph. If \(D=113\), only one cross edge is removed. The same two endpoints must acquire one new cross edge, which can only be the edge just removed. This is impossible.
* If \(m=115\) and \(D=113\), there is one extra site \(z\) not adjacent to either center. It cannot have changed degree one. Equality in \(D\ge m-k+a/2\) requires every nonfull site of changed degree at least two to have exactly two removed edges, both to other such sites. But the old induced graph on \(X\cup Y\) is a matching, and \(z\) has at most one neighbor in each of \(X,Y\) by the no-square rule. This graph has no cycle (the only possible cycle would be a triangle), so cannot support that 2-regular removed subgraph.

This proves the exact conditional first edit distance and the missing next value. In particular any genuinely different completions not related by that swap require at least 114 removed edges on the fixed scaffold. The number 112 counts removed edges only; symmetric difference counts twice that. Coordinate equivalence is not being counted as a new unlabelled graph.
