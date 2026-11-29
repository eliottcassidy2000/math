# The anchored blue triangle at every even order

**Proved.** For each even \(n\ge6\), there are three distinct strong, self-converse classes with blue arrows \(E_n\to B_n\to Q_n\to E_n\) in the open-to-closed orientation, where \(E_n\) is transitive with just the longest arc reversed and \(Q_n\) is its tile complement in the increasing frame. Its height is \(H(E_n)=2^{n-2}+1\). The theorem asserts these three arrows, not the absence of extra internal lines. At order six the literal witness is in the [first census](README.md).

## Two blue frames and two chains

Let \(n=2m\ge8\), \(R(i)=n-1-i\), and \(W^*\) be the reverse of a word with \(R\) applied to all entries. Both \(E_n\) and \(Q_n\) admit \(R\) as an anti-automorphism. The increasing frame is closed in \(E_n\) and open in \(Q_n\), hence gives \(Q_n\to E_n\).

Set \(s=2\) for even \(m\), \(s=3\) for odd \(m\). Partition \([1,m-2]\) into ascending consecutive blocks \(I_1,\ldots,I_r\): the first is \([1,s]\), and subsequent blocks have length two. Write \(b_i,c_i\) for the endpoints of \(I_i\). Form
\[
                     V=(m,I_r,\ldots,I_1,0),\qquad q=VV^*.
\]
This is a blue closed Hamiltonian frame of \(Q_n\). Within blocks follow consecutive ascending arcs. Between blocks descend by at least two. The middle uses \(0\to n-1\), and closure uses \(m-1\to m\). Let \(B\) be the tile complement of \(Q_n\) in \(q\), in its original physical labels. The line is \(B\to Q_n\), since the marked frame is closed in \(Q_n\).

Compare \(B\) to the increasing tournament. The reversed pairs are its unused consecutive arcs of \(Q_n\) and the descending jumps of \(q\). In the lower half, including contacts with the middle, this gives exactly
\[
 (0,1),\quad (c_i,b_{i+1}),\quad(m-2,m-1),\quad
 (0,c_1),\quad (b_i,c_{i+1}),\quad(b_r,m).
\]
Add their mirrors \((R(v),R(u))\) and the central pair \((m-1,m)\). The extreme arc stays increasing because \(q\) uses it.

Now relabel \(B\) by reading physical labels in an order \(F\): replace the prefix \((0,1,\ldots,s-1)\) with \((1,\ldots,s-1,0)\), make the mirrored change at the end, and transpose the two middle labels. In rank coordinates for \(F\), the reversed edges are exactly two vertex-disjoint increasing chains. To check this, first observe that the reordering toggles the central comparison and the old pairs \((0,j)\) for \(1\le j<s\) with their mirrors. Thus \((0,1)\) disappears as a reversal, and the old \((0,c_1)\), together with \((0,2)\) if \(s=3\), gives the new rank chain \((1,\ldots,s)\). The other lower chain starts at the new rank 0. For \(i>1\) the previous end is linked to \(b_i\), and the previous start to \(c_i\); use rank 0 for the first block's start. These are the two links to each next block in the displayed reversed-pair list.

At the top of the lower half call the chain ending in the last block's start \(L\), and the other chain \(U\). The full chains are \(L,(m-1),U^*\) and its mirror. Indeed the pair \((b_r,m)\) goes to the first central link from the last block's start, and the mirror of \((m-2,m-1)\) gives the link into \(U^*\). All listed reversed edges are accounted for, and there are no additional ones.

Name the chain starting at rank 0 by \(X\), and the other by \(Y=X^*\). The chains start at ranks 0 and 1 and end at ranks \(n-2\) and \(n-1\), respectively. Use the frame \(p=YX\) on \(E_n\). It has two increasing runs joined by \(n-1\to0\); it is reflected and open (first rank 1 beats last rank \(n-2\)). Its tile complement is the decreasing tournament except on the successive edges of its two increasing runs: the exceptional \(E_n\) arc \(n-1\to0\) was protected and already agrees with the decreasing orientation. Reading physical labels in reverse therefore gives the increasing tournament with exactly the same reversed chains \(X,Y\) found in \(B\). This is the required isomorphism for \(E_n\to B_n\). Each arrival supplies a closed frame, so all three tournaments are strong.

Finally \(E_n\) has two vertices of outdegree 1. In \(Q_n\) the only such vertex is 1, and its out-neighbor 2 has degree 2. In \(B\), in rank coordinates, the only vertex of outdegree 1 is \(n-1\). At an internal chain site the two reversals cancel in the outdegree; the initial and terminal sites respectively lose and gain one relative to the increasing tournament. The out-neighbor of \(n-1\) is the mirror of the successor of 0 in \(X\), an internal site whose degree is that successor rank. The successor is \(c_2\) if there is a second block, or \(m-1\) otherwise; it is at least 3. The three classes are distinct.

## The two outer partners are score-twins, but the return into \(E_n\) is unique

There is an all-order partial inducedness result. The score multisets are
\[
 d(E_n)=\{1,\ldots,n-2\}\uplus\{1,n-2\},\qquad
 d(B_n)=d(Q_n)=\{1,\ldots,n-2\}\uplus\{2,n-3\}.
\]
For \(Q_n\), the increasing-order interior label \(i\) has score \(i\), while the extreme scores are 2 and \(n-3\). For \(B_n\), only the chain endpoints change the increasing scores: initial sites 0 and 1 lose one each; terminal sites \(n-2,n-1\) gain one each. Thus \(B_n,Q_n\) also have the same score-cut profile and number of directed triangles. The respective triangle counts are \(n-2,2n-6,2n-6\). Their minimum vertex's neighbor detects a difference one step deeper.

When a frame is complemented, the middle scores become converse scores and the converse scores of the first and last sites change by \(+1,-1\). To move from the score multiset of \(E_n\) to the common multiset of \(B_n,Q_n\) requires incrementing 1 to 2 and decrementing \(n-2\) to \(n-3\); thus the original first and last scores must be \(n-2,1\). This holds for all colors. To list arrows arriving at \(E_n\), work backwards from its closed flags. It has just one directed Hamiltonian cycle, the increasing order closed by the longest arc. Among the rotations of that cycle only the increasing frame itself starts at score \(n-2\) and ends at score 1: the other first vertex of score \(n-2\) has predecessor of score \(n-2\), not 1. Consequently **\(Q_n\to E_n\) is the only internal arrow entering \(E_n\) from \(B_n\) or \(Q_n\)**, and has multiplicity one. There is no loop at \(E_n\): unchanged score multiset would require first score equal to last score plus one, which never occurs among those rotations. Full inducedness still needs to rule out extra arrows elsewhere in the triple.

## A second kind of size-six triangle: the return switches sheets

The previous size-seven onset for black triangles concerned **mixed** vertices. On paired vertices, order six already has the black triangle with one-side masses \(15\to31\to19\to15\) (merged masses 30, 62, 38). Each distinct join is a single arrow; the three nodes also have one loop each. The sheet flips of the arrows in order, using the lesser class mask for sheet zero, are \((0,1,0)\). Lifting one lap ends at the other converse class. Ignoring loops, the lift is therefore the single six-cycle of unmerged masks
\[
                      9\to41\to13\to11\to61\to10\to9.
\]
Loops respectively preserve, exchange and exchange the sheets. The sign product does not change if sheets at any vertex are renamed. This differs from a blue triangle of three self-converse classes, where each class is already a single node before merging. There are loop-free paired witnesses at orders seven and eight, also with negative sign product, with one-side masses \(73\to103\to115\to73\) and \(233\to285\to345\to233\).

In each example, the open flags along its three arrows have identical bit vectors on **all** reflection-fixed tiles: \((0,1)\), \((0,0,0)\), and \((0,0,0)\) respectively, in lexicographic free-arc order. Orienting by any of those tiles instead of the longest chord thus either preserves the cyclic orientation or reverses all three arrows together.

## In-degrees read off a hidden Hamiltonian-cycle statistic

Let \(C(T)\) count Hamiltonian cycles up to rotation and let \(A=|\mathrm{Aut}(T)|\). Cutting each directed cycle at any of its \(n\) gaps gives \(n C(T)\) labeled closed paths. The action on paths is free, so there are \(nC(T)/A\) closed tilings per unmerged class. In the directed merged graph, writing \(d^-_{\rm B},d^-_{\rm K}\) for the blue and reflection-compressed black in-degrees (counting a loop once),
\[
\begin{array}{ll}
 nC(T)/A=d^-_{\rm B}+2d^-_{\rm K}, &\text{self-converse classes},\\
 nC(T)/A=d^-_{\rm K}, &\text{paired classes, using either side's } T.
\end{array}
\]
At a self-converse node the nonfixed closed flags come in pairs and the fixed flags contribute only once. At a paired node the two constituent classes already supply opposite copies of the closed flags. By [Camion's theorem](https://arxiv.org/abs/2307.00912), the zero-in-degree nodes are exactly the reducible classes.

In a self-converse class the blue in-degree equals the number of automorphism orbits of Hamiltonian cycles fixed by converse, multiplied by 1 for odd order and 2 for even. For a fixed orbit, the set of pairs \((\text{cycle},\text{anti-automorphism reversing that cycle})\) has \(A\) elements by orbit–stabilizer. On the cyclic sites such a reversal is a reflection. It cannot fix two vertices of a tournament. Thus it fixes one gap in odd order and two in even order. Choosing a fixed gap gives a reflected closed path and dividing by the free path action gives the formula. In particular the blue in-degree is even in even order.

This recovers what the equal tiling counts hide: the size-five 11 and 13 have the same score-cut profile and equal blue degree but respectively one and two Hamiltonian cycles. At size six the two 29s with masks 45 and 90 likewise have the same cut profile and blue degree but respectively two and three Hamiltonian cycles.

## Replay

    python3 -B all_even.py 160
    python3 -B induced_probe.py 16
    python3 -B paired_triads.py

The first checks every arc of the explicit isomorphism, both reflected frames, and the degree separation. The second enumerates actual frames of the three constructed classes and independently distinguishes an induced triangle from mere existence. The third checks the colored joins and lift from the six unmerged class fibres.
