# Degree 57: no edit distances 113 through 139

This extends the [fixed-scaffold trade proof](TRADE.md). The distance \(D\) counts removed edges, half the symmetric difference. For any two hypothetical degree-57 Moore completions on the same fixed labelled radius-two scaffold:
* \(D=112\) is the least possible positive distance, realized only by transposing two leaf labels in the same branch.
* No \(113\le D\le139\) is possible.

This is conditional on the graphs under comparison and is not a nonexistence proof.

## 1. A red edge forces interior degree in the original board

Keep \(W\), \(m\), \(d_x\), and \(r_v\) as in the companion. For \(r\) an old removed neighbor of \(x\), each **unchanged leaf** adjacent to \(r\) must also see a new neighbor of \(x\), by the fixed-midpoint identity. It cannot see the new neighbor in \(r\)'s own branch (that pair already shares a head), and no other new neighbor can account for two such fixed midpoints. Hence at most \(d_x-1\) of the 56 leaf contacts of \(r\) go outside \(W\). The sharper conclusion, without any restriction on the number of untouched branches, is
\[
              r_r+d_x\ge57 .
\tag{1}
\]
This recovers full internal degree \(b-1\) in the minimum-change case \(d_x=58-b\), but also constrains vertices with more changed contacts.

Suppose \(D\le139\). As before \(b\le55\) would give \(D\ge b(58-b)\ge165\), so \(m\ge112\). If every \(d_x\ge2\), then \(m\le139\) and the number of sites with \(d_x=2\) is at least \(3m-2D\ge58\). By (1), all their removed incidences go to vertices with \(r_v\ge55\). Three such high vertices would have union of their old neighborhoods inside \(W\) of size at least \(165-3=162>m\) (pairwise overlap at most one). But two can accept at most \(2\cdot56=112\) incidences, less than the required 116. Therefore a changed-degree-one site exists, and \(b=57\).

Its old and new neighbors \(y,y'\) are in the same branch and are full, here of internal degree 56. As in the companion, if \(k_f\) is the number of full vertices, \(D\ge m-k_f\). From \(m\le2D\le278\) we have \(k_f\le5\): six full neighborhoods would occupy at least \(336-15=321\) sites. Then \(m\le144\), and a third full neighborhood would occupy a union of at least 165 sites. Thus exactly \(y,y'\) are full. Their disjoint old leaf neighborhoods \(X,Y\) and the two centers occupy 114 places, leaving a set \(Z\) of \(s=m-114\) extra changed leaves. With \(t=D-112\), the inequality \(D\ge m-2\) gives \(s\le t\) and establishes the lower bound 112 again.

## 2. Undo the transposition and contract the distance

The original board induces a matching (possibly partial) on \(X\cup Y\) apart from the center contacts: each side is independent, and two cross contacts at one site would create a square through the opposite center. A site of \(Z\) has at most one old neighbor in each side, also by girth. Every changed-degree-one site in \(X\cup Y\) sends its old center contact to the other center in the new board: both old and new contacts must be to full sites, and those are just \(y,y'\).

Let \(c\) be the number of old center edges still present in \(H\), and let \(Q\) be the number of sites of \(X\cup Y\) whose changed degree is at least two. Each of the \(c\) sites keeping its old center edge needs at least two **noncenter** removed edges. As \(G[X\cup Y]\) is a matching, such a site needs at least one neighbor in \(Z\). Thus \(c\le2s\). Every other high-change site in \(X\cup Y\) needs at least one noncenter removed edge. Every site in \(Z\) has changed degree at least two (it is adjacent to neither full center in \(G\)), all via noncenter edges. There are exactly \(t+c\) removed noncenter edges. Summing their degrees gives
\[
2(t+c)\ge 2c+(Q-c)+2s,\qquad Q\le2t+c-2s\le2t .
\]
Now transpose \(y,y'\) in \(H\) to obtain \(H^\tau\); this keeps the labelled scaffold. Noncenter differences still number \(t+c\), and only the \(Q\) high-change sites can fail to have their original center contact restored. Therefore
\[
                   D(G,H^\tau)\le t+c+Q\le5t .
\tag{2}
\]
In particular \(t=0\) forces \(H^\tau=G\). A same-branch transposition of two leaves really removes 112 edges, two in each of the 56 strips at that branch, so equality is exact.

To prove the gap, suppose the smallest positive distance other than 112 in the stated range is \(D\). Then \(5(D-112)<D\), so (2) must land at 0 or 112. The first would make \(H\) a single transposition of \(G\), contrary to \(D\ne112\). The second would make \(H\) the composition of two leaf transpositions applied to \(G\). Two identical transpositions give distance zero. Two from the same branch otherwise move three or four leaf labels and remove 168 or 224 edges, by the strip bijections. Two from distinct branches remove at least 220 edges already on the 55 strips from each of those branches to the rest. None lands in the claimed interval. This proves the gap without assuming the compared graphs have any automorphisms.

Inequality (1) marks each old/new branch contact by how much of the rest of the graph it is allowed to see. Inequality (2) is the resulting normalization, not a claim of pairwise uniqueness of all completions. At 140 the bound \(5(D-112)\) no longer strictly decreases \(D\); one would need a stronger contact estimate or a different argument to continue.
