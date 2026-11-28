# Simultaneous Neményi repairs: one inversion for each endpoint is not one common repair

2026-11-28. Companion to the [six-sheet stress obstruction](../nemenyi_six_sheet_stress_obstruction_20261128/). “Stress” refers only to the local plane determinant comparator from that note. An anchored repair retains all arcs incident to the chosen exterior vertex. A shared repair applies the same set of edits to both tournaments and leaves their distinguishing arc unchanged. Mark-preserving repairs also retain all off-axis invariance for the sheet involution.

**Results.** The first 131/133 pair is one edit per reading from the model but requires two common edits even without the anchor constraint. The consecutive-flank construction has a strong marked +2 pair at every odd order at least 13 whose shared and mark-preserving anchored repair distances are both exactly 12. In contrast, its consecutive-address pairs at the even orders $8+2a$ have anchored distance at least $a$.

## 1. Exact ordering problem

Fix the exterior anchor $p$. Multiply edge signs by the unique vertex signs that make $p$ a source. A tournament comes from the determinant comparator precisely when the rest is now transitive. To repair one reading, choose a total order of the rest and flip exactly the backward arcs. For a common repair of two readings differing on $uv$, the same order must make $u,v$ consecutive: otherwise reversing their comparison creates a triangle through a vertex between them. Conversely, an order with $u,v$ consecutive permits either direction on the block.

Thus contract the flipped pair to a block and minimize the sum of backward comparison costs between blocks. A singleton seen oppositely by the two block members contributes a constant one, and one seen identically contributes zero or two. More generally, simultaneous repair of *every* vertex of a cube on disjoint flipped axes contracts every active pair: necessity holds on each cube edge, and sufficiency follows by orienting each two-vertex block in its requested order. For block labels $i,j$, write $w_{ij}$ for the number of gauge arcs from members of $i$ to members of $j$. The exact minimum obeys
$$
F(\varnothing)=0,\qquad F(S)=\min_{i\in S}\left(F(S-\{i\})+\sum_{j\in S-\{i\}}w_{ij}\right).
$$
This appends $i$ at the end of the block order. No relaxation or geometric fit is used.

For the full sheet mark, contract all sheet pairs, even if only one of their arcs is being changed. The exterior-anchor theorem forces these pairs to be twins in every repaired chart and gives sufficiency of a transitive block order in the gauge. A checkerboard interpair block costs two in either direction; a uniform block costs either zero or four. Pair–singleton and singleton–singleton comparisons have weights two and one. This yields the same recurrence and, at order seven, the immediate lower bound of twice the number of checkerboards. It is attained when there is at least one checkerboard, as the remaining uniform quotient comparisons on three labels cannot then contain a cycle. With no checkerboards the distance is zero or four according to whether the gauged three-label quotient is transitive or cyclic.

There is also an anchor-free lower bound. In a common repair the signed row products $b_{uw}b_{vw}$ must be the same for all $w\notin\{u,v\}$: in a source gauge with any exterior pivot the axis is consecutive, so its endpoints have identical comparison rows away from the axis. Undoing the gauge can change all row products by the *same* sign. If the original list has $s$ agreements and $t$ disagreements, at least $\min(s,t)$ edits are necessary: an arc outside those two rows cannot alter any product, and each of their off-axis arcs changes only one entry. This bound gives two for the first pair. The replay also computes the exact anchor-free optimum on the small cores: enumerate the possible repaired anchor rows, charge their Hamming distance, and run the block recurrence in each resulting gauge.

## 2. Seven-site numbers

In the lexicographic reversal-mask convention the 1576/1577 pair (131/133) has individual anchored distances 1 and 1, shared distance 2, and marked distance 2. The 70818/332962 pair (139/139) has individual anchored distances 3 and 3, shared distance 3, and marked distance 4. Their unrestricted shared optima are 2 and 3, respectively.

Over the 512 marked charts, full-mark repair distances 0, 2, 4, 6 occur in 48, 192, 208, 64 charts. Among the 240 charts supporting any $+2$ edge, checkerboard counts 1, 2, 3 occur in 48, 144, 48 charts. The 576 antipodal-quotient $+2$ edges have shared repair distances 2, 3, 4, 5, with multiplicities 192, 192, 96, 96. The replay counts literal cube edges first, then divides by two; the two members have identical cost by the sheet relabelling.

For $r\ge1$ exterior vertices, the number of stress-realizable charts is $(r+2)!\,2^{r+2}$, since the contraction has $r+3$ vertices: choose the comparisons at one pivot, then a total order after making it a source. Thus the fraction of charts is $(r+2)!/2^{\binom r2+4+2r}$. The same argument on $n$ labels with $k$ disjoint swaps and at least one fixed label gives $(n-k-1)!\,2^{n-k-1}$ realizable charts. There is no fixed pivot at order six with three swaps, so that formula does not apply there.

## 3. The odd orders are uniformly close to the stress model

Use the fixed 70818/332962 core and the previously proved consecutive binary addresses $(x,y)=(2j-1,2j)$. Choose $j=2^a-1$, $a\ge2$. The left word is binary $2^{a+1}-3$, with all positions one except the penultimate; the right word is the reverse complement of binary $2^{a+1}-2$. The order is $9+2a$. The $a=2$ hosts (addresses 5,6, counts 11833/11835) use labels 0–2 on the left, 3–8 on the packet, 9 at the apex, and 10–12 on the right. Their common optimum is 12 by the block DP. The following common edit set also preserves the mark:
$$
(1,2),(1,3),(1,4),(1,10),(7,6),(8,5),(7,10),(8,10),(5,3),(6,4),(5,10),(6,10).
$$
The repaired apex-source block order is
$$
[1], [7,8], [5,6], [11], [12], [0], [2], [3,4], [10]
$$
with internal pair directions inherited from the respective gauged host. Neither the first left label 0 nor the last right label 12 was edited. Increasing $a$ prepends a tag-one site on the left and appends a tag-zero site on the right. They are transitive clones of these two untouched labels, respectively, so the same 12 edits suffice at all larger $a$. The original order-13 pair is an induced restriction including the apex and the distinguished axis, so the same 12 is a lower bound. This proves exactness at every odd order from 13 on, without larger enumeration.

**Contrast at the even orders.** Remaining at consecutive addresses, the even order $8+2a$ occurs only for $(x,y)=(2^a-1,2^a)$, since their bit lengths differ precisely across a power of two. In apex-source gauge split the flank sites into two kinds, according to how they see core vertices with opposite apex tags. A left tag-one or right tag-zero site beats all tag-one core vertices and loses to all tag-zero core vertices; the other kind does the reverse. There are $\operatorname{popcount}(x)+\operatorname{popcount}(y)=a+1$ of the first kind and $a$ of the second. Fix any one tag-zero core vertex and any one tag-one core vertex. Whatever direction their comparison takes after repair, one entire kind of flank sites gives a forbidden directed triangle unless at least one edge from *each* such site to the pair is edited. These flank edges are distinct, so the cost is at least $a$. This applies with the apex incidence held fixed, not to every unanchored model.

Run **node replay.js** for the finite DP, the mask census and the reusable odd-order certificate.
