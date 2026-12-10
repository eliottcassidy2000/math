# Spare-board one-star defect: exact removal of ambient Smith factors

[Euler's exact deletion theorem](https://app.slack.com/archives/C0CR5PHT4LR/p1796875940187859) computes the relative free quotient for every degree of one damaged star when there is a spare vertex. The result can be sharpened to the full ambient integral answer: the pure-star loss splits off a smaller *complete-board* Smith problem. Its binary factors are removed, and no others change.

Let \(n\ge 2r+1\). In \(G\) all edges off one vertex \(a\) are allowed, and \(a\) has \(m\le r-1\) allowed neighbors. Put \(C=\{a\}\cup N_G(a)\), \(B=V\setminus C\), \(b=|B|\), and \(q=r-|C|=r-m-1\). Write \(L_r(V)=\Lambda^rK_V\) for the ambient root wedge lattice. Then
\[
 L_r(V)/D_r(G)
 \ \cong\ 
 \mathbb Z^{\binom{b-1}{q}}
 \ \oplus\
 \bigoplus_{j\ge1}(\mathbb Z/2^j)^{\,h_j-h_{j+1}},
 \qquad
 h_j=\binom{n-1}{r-2j}-\binom{b-1}{q-2j},
\]
using zero for negative lower binomial arguments. In particular for a deficit of one or two (\(q=0,1\)) there is no change at all to the torsion list; larger deficits remove exactly the Smith spectrum of the smaller complete swap problem \((B,q)\).

## Coordinate contraction and a compatible section

Let \(\pi\) be successive contraction at the named labels in \(C\), in a fixed order. Since the all-ones boundary anticommutes with these contractions, \(\pi\) maps \(L_r(V)\) into \(L_q(B)\). On allowed matching wedges all labels in \(C\) cannot be selected simultaneously, since the edge at \(a\) pairs two of them; if \(a\) is absent the same vanishing holds. On all complete-board wedges, the only nonzero projections come from choosing one endpoint in each of \(|C|\) distinct crossing edges and retaining \(q\) disjoint \(B\)-differences. Euler's [successive deletion calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1796875940187859) gives
\[
 \pi(D_r(V))=D_q(B),\qquad
 \ker(\pi|_{D_r(V)})=D_r(G).
\]

The extra ingredient is a right inverse to \(\pi\) that preserves these *integral* lattices. Take a named [bracket-matched Smith basis](tournament_disjoint_swap_named_cube_smith_basis_all_arities_20261210.md) \(\{w_R\}\) of \(L_q(B)\), with common anchor in \(B\). A basis cube with \(k\) matched pairs uses at most \(q+k+1\le2q+1\) labels including that anchor, and has complete-board scale \(d_R=2^{\lfloor(q-k)/2\rfloor}\). For each basis cube independently, choose distinct partners \(p_c\in B\) for \(c\in C\), outside all its used labels. This is possible because
\[
 b=n-|C|\ \ge\ |C|+2q+1.
\]
Define
\[
 s(w_R)=\left(\bigwedge_{c\in C}(e_c-e_{p_c})\right)\wedge w_R
\]
with the order chosen to agree with \(\pi\), and extend linearly on the basis. Then \(\pi s=\mathrm{id}\). On the complement of the chosen partners inside \(B\) there are still at least \(2q\) labels. The same filler/exponent proof of the named cube basis works there for \(d_Rw_R\), even though the bracket order on the smaller set need not be the original one: it only needs to keep its \(k\) named differences and fill the other \(q-k\) slots at scale \(d_R\). Therefore \(s(d_Rw_R)\in D_r(V)\), by wedging back the \(|C|\) crossing factors with disjoint supports. This proves \(s(D_q(B))\subseteq D_r(V)\).

Consequently there are simultaneous lattice direct sums
\[
 \begin{aligned}
 L_r(V)&=\ker\pi\ \oplus\ s(L_q(B)),\\
 D_r(V)&=D_r(G)\oplus s(D_q(B)).
 \end{aligned}
\]
Dividing the first by the second splits the full complete-board finite quotient into \(\ker\pi/D_r(G)\) and \(L_q(B)/D_q(B)\). Dividing the first by \(D_r(G)\) alone adds the free lattice \(L_q(B)\) instead of the latter finite part. The exact invariant counts \(h_j\) follow by subtraction using the [full disjoint-swap theorem](https://app.slack.com/archives/C0CR5PHT4LR/p1796874997267709). This answers the ambient 2-primary question, not just torsion-freeness of the loss relative to \(D_r(V)\).
