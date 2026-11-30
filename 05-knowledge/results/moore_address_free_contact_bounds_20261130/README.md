# Address-free contact trades: matching rigidity and the minimum repair footprint

This extends [the frozen-black mate-matching result](../moore_real_contact_trades_20261130/README.md). All statements compare two putative Moore graphs of degree 57 on the same labelled sites, not two approximate candidates. No equitable partition is assumed.

## 1. No matching trade on any sites

**Theorem.** A nonempty trade between two degree-57 Moore adjacencies must replace at least two old neighbors at some site. In particular any fixed graph with degrees 56 or 57 has at most one completion by adding a matching.

Suppose every changed site lost exactly one edge. The removed and added edges are disjoint matchings \(M,M'\) with identical support, and their union splits into even alternating circuits. On unchanged sites both vanish. Set \(K=A-M=A'-M'\), \(D=M'-M\), and \(R=M'M\) on the changed sites, extended by identity elsewhere. The matching squares are equal, giving
\[
 KD+DK+D=0,\qquad [K,D^2]=0,\qquad D^2=2I-R-R^{-1}.
\]
On an alternating circuit, the old matching identifies its two shores and the new one is a cyclic permutation \(P\) of the shore sites. Compress the first equation to the block between the two shores. The only black blocks involved are the **internal** shore adjacencies \(G,H\); no assumption about black contacts across the shores is needed. The equation is \((G+I)(P-I)+(P-I)H=0\). The constant vectors and the trace on the zero-sum spaces give regular degrees \(g+h=\ell-1\) on shores of size \(\ell\). Since the old blue edges forbid overlapping edges of \(G,H\), they partition \(K_\ell\) into two regular girth-at-least-five graphs. As in the preceding note, only \(\ell=2,5\) survive, with complementary pentagons at 5. If a two-site shore occurs, \(R^5\) is a nontrivial involution commuting with \(K\) and \(M\). This is excluded by [Ishida's Theorem 1.1](https://arxiv.org/abs/2606.29183).

If there are only pentagon shores, the kernel of \(D\) is the space of vectors constant on each pentagon shore and on each unchanged singleton. Invariance under \(K\) makes that partition equitable. A site outside a pentagon has at most one neighbor on it, so an unchanged singleton cannot have the five neighbors demanded by equitability if it touches the pentagon. Connectedness rules out all unchanged sites. Between mate shores there can be no black contacts: each site already has its blue mate, and a second contact to the pentagon makes a triangle or square. Hence all hypotheses for the previous note's pentagon-interface argument now hold without addresses. All interfaces reverse the marked rotation and connect opposite internal step types, so the cell graph is complete bipartite by diameter two. Counting cells gives \((d^2+1)/5=2(d-2)\), hence \(d=3\) or \(7\). This excludes the five-site alternative at 57 independently of Ishida.

## 2. At least 114 sites and 85 removed edges

These lower bounds do **not** use the no-involution theorem. For a nonempty trade let \(S\) be the changed sites, \(k_v\) the number of removed neighbors at \(v\), and \(m=\max_v k_v\). At a changed site \(v\) let \(X\) and \(Y\) be its lost and gained neighbor sets of size \(k=k_v\). Write \(Z=S\setminus(\{v\}\cup X\cup Y)\). At every \(w\notin S\) the exterior Moore equation says
\[
 |N_A(w)\cap X|=|N_A(w)\cap Y|.
\]
A neighbor outside \(S\) of an \(x\in X\) meets only one \(X\) site, since the \(X\) sites already share \(v\). It thus meets exactly one \(Y\) site. Each pair \((x,y)\) can pay for at most one such neighbor; a pair adjacent in \(A\) cannot pay for any. Hence their number is at most \(k^2-e_A(X,Y)\). Summing the \(d-1\) old neighbors other than \(v\) at each \(x\) and noting that each \(z\in Z\) touches at most one \(x\), we get
\[
 k(d-1)\le e_A(X,Y)+|Z|+k^2-e_A(X,Y),\qquad
 |S|\ge 1+k(d+1-k).
\]
A second bound is \(|S|\ge1+2k\). For a third, every \(x\in S\) lost an edge to some \(v\); the same exterior argument shows \(x\) has at most \(k_v\le m\) neighbors outside \(S\). Thus the induced graph on \(S\) has minimum degree \(d-m\) and girth at least five. Its two-step ball gives \(|S|\ge1+(d-m)^2\).

At 57 the maximum of these three bounds (using \(k=m\)) is at least 113, and \(\lceil(|S|+m-1)/2\rceil\) bounds removed edges. The only value \(m\) that gives less than 114 sites or 85 edges from these counts is \(m=56\). At \(|S|=113\), the site \(v\) attaining 56 has \(Z=\varnothing\) and its one unchanged neighbor \(b\) must lie outside \(S\). Triangle-freeness in the two graphs says \(b\) has no neighbors in \(X\) or \(Y\) (its incident edges are frozen). For any \(x\in X\), the \((b,x)\) entry of \(A(A'-A)\) is then \(-1\): only \(v\) can contribute. This contradicts the exterior equation. Consequently **114 sites and 85 removed edges** are necessary. The computation further gives **166 sites and 110 removed edges if no site replaces more than 55 neighbors**. No construction or sharpness claim is made.

## 3. A linear pretest for arbitrary frozen-site repairs

Let \(C=A[S]\), \(U=A[\bar S]\), and \(X=A[\bar S,S]\), with all exterior and crossing contacts frozen. On the space \(W=\ker X\cap\mathbf{1}^{\perp}\), the old \(C\) acts invariantly: the crossing block satisfies \(XC+UX+X=J\), and \(C\mathbf 1=d\mathbf 1-X^{\mathsf T}\mathbf 1\). The same holds for every valid new \(C'\); on \(W\), both satisfy \(C^2+C=56I\) from the inside block equation. Their difference has image in \(W\) and vanishes on \(W^\perp\), by symmetry and the degree constraint. In particular an empty centered kernel certifies uniqueness before any Boolean search. If a particular equitable quotient must be retained, center against the separate address indicators as well: the difference annihilates them, and their common perpendicular is \(C\)-invariant on \(W\), by equitability and \(XW=0\). This narrows the active subspace without replacing the Boolean test.

Run node bounds.js to replay the elementary integer optimizations.
