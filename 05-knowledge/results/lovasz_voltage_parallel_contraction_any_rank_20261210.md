# Complete parallel classes in voltage Hamilton trees: exact higher-rank contraction

Extend [Gauss's rank-two affine voltage census](https://github.com/eliottcassidy2000/math/commit/aed7a3f9aab4e35595aceb10e59cfc7f907ab930). Work in the same lift model, replacing its projected affine plane by \(G=\mathbf F_p^r\). A labeled switch projects to a full affine line. We use the order-independent incidence-tree joining rule of that model; nothing here asserts Hamiltonicity outside the lift class. Give each line in direction \(d\) a nonnegative multiplicity \(w_d\). The absolute minimum number of switches is \((p^r-1)/(p-1)\), and it is attained **if and only if the available directions span \(G\)**.

Necessity of spanning is immediate: each line move preserves the coset of the linear span of the allowed directions. For sufficiency pick an ordered basis of available directions. First use all parallels of the first direction; contract them, and continue in the quotient using the next direction. This makes a spanning incidence tree and therefore a minimal cycle. The tree line count is forced by vertices versus edges, since each line contributes exactly \(p-1\) joins. For a fixed such basis, the number of choices in this construction is
\[
 \prod_{i=1}^r\big(p^{i-1}w_{d_i}\big)^{p^{r-i}} .
\]
At level \(i\), there are \(p^{r-i}\) prescribed parallel lines in the quotient by the first \(i-1\) directions and each has \(p^{i-1}\) lifts in the chosen original direction. This counts the fixed ordered construction, not a union over bases.

## Exact contraction and rank three

Write \(\mathcal T_r(\mathbf w)\) for the weighted count of spanning incidence trees of affine lines. For a given direction \(d\), trees containing its full parallel class are counted by
\[
 w_d^{p^{r-1}}\mathcal T_{r-1}(\overline{\mathbf w}_d),\qquad
 \bar w_e=p\sum_{\substack{f\ne d\\ f\bmod d=e}} w_f .
\]
Indeed contracting each of the \(d\)-lines (as a star in the incidence graph) to its coset gives the affine quotient \(G/d\). Each nonparallel original line maps bijectively onto a quotient line, so every remaining line node is preserved with exactly its quotient incidences. Contracting disjoint trees preserves and reflects the tree property. For a given quotient line and fixed original direction \(f\) over its direction \(e\), its preimage is an affine plane containing exactly \(p\) parallel lifts in direction \(f\). This proves the weight; each lift choice is independent because quotient incidence is the only condition after the contraction.

Two complete parallel classes in distinct directions contain a rectangle and cannot belong to one incidence tree. Therefore these contributions are disjoint. For \(r=3\), insert Gauss's exact \(\mathcal T_2\) formula to count **all** minimum-switch cycles containing any complete parallel class. For all directions of unit weight this number is
\[
              (p^2+p+1)(p+2)p^{2p+4}.
\]
Indeed there are \(p^2+p+1\) choices of \(d\); for any choice each quotient direction has \(p\) original directions above it and \(p\) lifts per support, hence weight \(p^2\). The quotient plane has \(p^2(p+2)\) line trees, each with \(p+1\) lines.

## Binary benchmark: complete classes are a small part of the answer

For \(p=2\) an affine line is an ordinary edge. Fourier diagonalization of the weighted Cayley Laplacian and Kirchhoff's theorem give the full count for any rank:
\[
 2^{-r}\!\!\prod_{\chi\in G^*\setminus\{0\}}
           \left(2\sum_{d:\chi(d)=1}w_d\right).
\]
The factor vanishes precisely if the available directions fail to span. With all directions present and unit weights the graph is complete on \(2^r\) sites and the answer is \( (2^r)^{2^r-2}\). At \(r=3\), the rank-three parallel-class formula counts only \(7168\) of \(262144\) trees. The eight full pencils (stars) are disjoint from that class and still leave many others. Thus the two exact plane templates do not classify higher rank, even though contraction preserves every lift label in the subclass.
