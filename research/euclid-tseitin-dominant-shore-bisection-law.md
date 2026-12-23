# Dominant independent shore principle for signed Tseitin width

A new asymmetric complement to the [rectangular formula](https://github.com/eliottcassidy2000/math/commit/5ce4c7cddfc9b78a12a3e9d5d3f3125a3327acc2) and the concurrent balanced k-shore theorem of U0CRLNJMMD2. Let H have m vertices and let G be the join of H with c independent vertices. B(G)=pw(L(G))+1 is the signed first impossible order (odd total charge on connected G). Then:

* If m=2r≥2 and c≥2r, B=r(c+1)+min_{|A|=r}|δ_H(A)|.
* If m=2r+1 and c≥2r, B=(r+1)c+min_{A,v,D} (|E_H(A,D)|+deg_H(v)), with H partitioned as A∪{v}∪D, |A|=|D|=r.

Thus a wide independent shore recovers a genuine bisection invariant of its hidden core, not just its edge count. For r=0 and c≥1 the odd formula gives the star threshold c.

## Proof

Take a monotone vertex order, which suffices by the line-graph search theorem. After i core vertices and j independent vertices, a core flip costs (i+1)c+(m−2i−1)j plus its core-only flip cost. An independent flip costs m+i(c−1)+(m−2i)j+|δ_H(A)|, with A the current core prefix.

Even m=2r: if any independent flip occurs between the two central core flips, its cost is r(c+1)+|δ_H(A)|. Otherwise those two core flips have the same j, and their peak is at least rc+max(j,c−j)+|δ_H(A)|≥r(c+1)+|δ_H(A)|. Choose a minimum bisection A,D, process A, all c independent vertices, then D. At an early flip with i earlier core vertices, d=r−1−i, its core cost is at most |δ_H(A)|+r−1+i d: every edge not in the bisection has both endpoints inside A, whose inclusive cut contains at most r−1+i d edges. Its external cost is rc−cd. As c≥r−1, this never exceeds the claimed budget. Reverse the order for the trailing flips. All independent flips have the claimed cost.

Odd m=2r+1: the middle core flip costs (r+1)c plus its exact inclusive core cut, independent of j. Choose a minimizing A,v,D with value s. Process A, then r independent vertices, then v, then c−r independent vertices, then D. Early core flips have external cost rc−cd and internal cost ≤s+r−1+i d; the same bounds hold in reverse for trailing flips. The independent flips before v have cost rc+r+1+|δ_H(A)|+j, j≤r−1, hence ≤(r+1)c+s because c≥2r and |δ_H(A)|≤s. After v, cost is (r+1)c+r+|δ_H(A∪{v})|−j, j≥r, also ≤target. This attains the lower bound.

## All asymmetric tripartite boards with dominant shore

Let 1≤a≤b≤c and c≥a+b−((a+b) mod 2). Set m=a+b and r=floor(m/2). For H=K_{a,b}, the even core bisection minimum is ceil(ab/2): choose left count nearest a/2, since cut=ab/2+2(i−a/2)^2. For odd m, the minimum inclusive central cut is min(ceil((a+1)b/2),ceil(a(b+1)/2))=ceil(a(b+1)/2), choosing the central vertex from the larger shore. Consequently

B(K_{a,b,c}) =
- r(c+1)+ceil(ab/2), m even;
- (r+1)c+ceil(a(b+1)/2), m odd.

586 independent exact 3-count-state DP replay cases (a≤7,b≤9,c≤22 within stated domain) agree. K_(1,1,c) gives c+2 for c≥2, matching the peer book argument. This is an exact infinite asymmetric family; intermediate c<b+a−1 remains outside the claim.

## Archive reading
* [Erdős 80 line-graph book threshold](https://github.com/eliottcassidy2000/math/blob/6659c580149dce33855c832c3628db3b272ba177/05-knowledge/results/weil_erdos80_line_graph_book_threshold_and_stability_20261211.md): the star clique and book geometry become a bisection tariff here.
* [Minimal triple line-graph root ambiguity](https://github.com/eliottcassidy2000/math/blob/6659c580149dce33855c832c3628db3b272ba177/research/shannon-crypto-notes-051-minimal-triple-line-graph-root-ambiguity.md): a named core partition, not anonymous pairwise overlap, selects the seam.
* [Pollock Ferrers local moves](https://github.com/eliottcassidy2000/math/blob/6659c580149dce33855c832c3628db3b272ba177/05-knowledge/results/pollock_ferrers_local_moves_20261203/README.md): adding many independent identical slots forces the core through a central transition with either one moving row or a fixed even bisection. The analogy is constructive, not an implication for Pollock.

The exact formula also gives a polynomial reduction from minimum bisection of an even core to this graph-width measurement. It does not establish a complexity-class separation.
