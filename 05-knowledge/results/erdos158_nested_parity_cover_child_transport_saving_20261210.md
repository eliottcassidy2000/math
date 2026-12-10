# A child-transport move improves the nested #158 repair constant

2026-12-10. Refines [Euler's nested parity cover](https://app.slack.com/archives/C0CR5PHT4LR/p1796891750325809); for the original Slack derivation see [the fixed cover and moving windows](https://app.slack.com/archives/C0CR5PHT4LR/p1796891750325809). This is a strict improvement for one cover that works at every height, not an assertion of optimality or a proof of #158.

Use the subtractive Euclidean forest of unordered positive gap labels \((x,y)\), \(x\le y\): parents subtract the smaller coordinate from the larger; children of an unequal pair are \((x,x+y)\) and \((y,x+y)\). Normalize by dividing both entries by their common power of 2. The starting fixed cover chooses every odd-odd node, and mixed nodes \((e,o)\) with even coordinate \(e\) and odd coordinate \(o\) when \(\lfloor o/e\rfloor\) is odd. Its leading number of types of span \(x+y\le H\) is \(C_0H^2\) with \(C_0=(3-2\log 2)/12\). As in the nested parity construction and the one-point-per-type theorem, a type chosen here costs one actual deletion when realized, and AP root handling costs \(O(H)\).

**Swap rule.** For every unequal odd-odd node \((x,y)\) whose mixed parent is already selected, unselect the node and select its two mixed children instead. The old parent is mixed with \((e,o)=(y-x,x)\); its quotient \(\lfloor x/(y-x)\rfloor\) is odd exactly at an eligible node. Both children were previously unselected, since their odd coordinate is strictly smaller than their even coordinate. Distinct eligible nodes have disjoint child sets by uniqueness of the Euclidean parent. No two odd-odd nodes are adjacent, so every swap remains valid simultaneously: the parent edge is still covered at the parent, and both child edges are now covered at their children. Equal roots can be retained.

**Exact density saving.** Let \(r=y/x\). On one odd-odd chart, the eligible slope region is the disjoint union of
\[
 R_j=(1+1/(j+1),\ 1+1/j],\qquad j\ge1\ \text{odd}.
\]
At a fixed slope \(r\), span cutoffs for the node and its two child images impose respectively \(x\le H/(1+r),H/(2+r),H/(1+2r)\). The odd-odd lattice-type density, summed over the common powers of two, is \(1/3\), since \(1/4\sum_{\ell\ge0}4^{-\ell}=1/3\). The two child maps are unimodular and injective on their address domains, so the counts of new types can be computed on their preimages with the same factor. Under \((x,r)\mapsto(x,rx)\) the area Jacobian is \(x\). The coefficient of \(H^2\) therefore becomes
\[
 C_1=\frac{3-2\log2}{12}
  -\frac16\sum_{j\ge1,\ j\ {\rm odd}}\int_{R_j}
 \left(\frac1{(1+r)^2}-\frac1{(2+r)^2}-\frac1{(1+2r)^2}\right)\,dr
  =0.13274756\ldots .
\]
Area-to-count requires only a finite union of rational polygons after discarding all slopes \(1<r<1+\epsilon\), whose grid and area contribution tend to zero uniformly after normalizing by \(H^2\). Common dyadic scales can first be truncated with geometric tail. The saving integrand is positive throughout \(1\le r\le2\): the two positive terms relative to the first are at most \((3/4)^2\) and \((2/3)^2\), whose sum is less than 1. The first band alone saves exactly \(1/1008\). The numerical series can be bounded by an \(O(1/J)\) tail, since all remaining intervals fit in \((1,1+1/J]\).

The fixed cover now has \((C_1+o(1))H^2\) labels through span \(H\). For nondecreasing moving windows \([a,a+H(a)]\), use the same cover and choose the inherited common point of each realized qualifying chosen type. If a chosen point is at most \(N\), the motif triggering it starts at most \(N\), so its span is at most \(H(N)\). Thus a single deletion set inherits the improved through-\(N\) bound. The mechanism is to move a local decision upward in height only when its parent already pays for the incoming comparison; it adds two types eventually but lowers their density in every large cutoff.
