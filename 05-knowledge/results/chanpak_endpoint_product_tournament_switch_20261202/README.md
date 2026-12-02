# A real tournament switch subtracting marked-endpoint products

This addresses the repair problem from the [binary-matrix boundary](../chanpak_binary_matrix_one_defect_boundary_20261202/README.md). Simply reversing a connector in an ordered join does not produce the count of a missing contact: the new backward arc creates a counterflow. We give an exact product formula, a five-vertex switch that holds this counterflow fixed, and a binary construction for arbitrary marked endpoint counts.

## What reversing a contact actually does

Let \(A,B\) be tournaments, \(u\in A,\ v\in B\). Let \(H(D)\) count spanning directed paths, \(S_w(D)\) those starting at \(w\), and \(E_w(D)\) those ending at \(w\); set \(H(\varnothing)=1\). Join \(A\) before \(B\) with all arcs forward, then reverse just \(u\to v\). Define
\[
 L_A(u)=\sum_{\substack{W\subseteq A\\u\in W}} H(A\setminus W)S_u(A[W]),\qquad
 L_B(v)=\sum_{\substack{W\subseteq B\\v\in W}} E_v(B[W])H(B\setminus W).
\]
Then the new tournament has exactly
\[
             H(A)H(B) + L_A(u)L_B(v)-E_u(A)S_v(B)
\]
paths. Those lost were exactly the original paths using \(u\to v\). Each gained path uses \(v\to u\) and decomposes uniquely into four consecutive chunks:
\[
                A_1,\quad B_1\ {\rm ending\ at}\ v,\quad
                A_2\ {\rm starting\ at}\ u,\quad B_2 .
\]
Here \(A_1,B_2\) may be empty. The other transitions, when present, go forward and cannot use the absent \(u\to v\); the independent choices of the two splits give the product.

In particular reversing this connector can **never** lower the count compared with the ordinary ordered join. The singleton term gives \(L_A(u)\ge H(A-u)\ge E_u(A)\), and similarly on the right. If \(u\) has an outneighbor in \(A\), the two-vertex term makes the first inequality strict. Likewise any inneighbor of \(v\) makes the right counterpart strict. Conversely a sink \(u\) and source \(v\) give equality by those same singleton terms and the endpoint definitions. The strictness criterion includes singleton blocks.

## Neutralize the counterflow instead of trying to delete it

Use the strong five-vertex tournament \(A\) with outgoing masks \((16,1,3,7,14)\), marking \(u=0\). Reverse the internal arc at \(\{2,4\}\), giving \(A'\) with masks \((16,1,19,7,10)\). The exact profiles \((H,L_A,E_u)\) are
\[
                      (9,9,1),\qquad(9,9,3).
\]
The replay computes them by independent endpoint subset DP. For **any** marked \(B,v\), this same physical internal flip is invisible while the interface is all forward. Once \(v\to u\) is activated, the internal flip changes the total from
\[
             9[H(B)+L_B(v)]-S_v(B)
       \quad\hbox{to}\quad
             9[H(B)+L_B(v)]-3S_v(B).
\]
The subtraction is exactly \(2S_v(B)\), with both the original join term and the counterflow term fixed. The internal and interface arcs are disjoint even in their vertices. Using a copy of this device in reverse orientation for \(B\) provides \((S_v,S'_v)=(1,3)\) and the complete square of physical counts after crossing:
\[
                   \begin{pmatrix}161&159\\159&153\end{pmatrix}.
\]
Its mixed difference is \(-4=-(3-1)(3-1)\). This is not an independent-gain rectangle; it is an exact product interaction between two disjoint real arc reversals.

## All endpoint counts occur, with logarithmic order

For \(s\ge0\) choose \(k\ge1\) with \(s<2^k\). Take a chain on \(0,\ldots,k+1\) with only the extremal arc reversed to \(k+1\to0\). A path is either the original increasing path, or uses the reversed arc: choose a subset of internal sites to put before \(k+1\) and put their complement after 0, each in increasing order. Among paths starting at the internal site \(i=1,\ldots,k-1\) the counts are \(2^{k-i}\); the count starting at \(k+1\) is one. These designated vertices give exactly the weights \(2^{k-1},\ldots,2,1\). Add a vertex \(v\) beating the designated starts in the binary expansion of \(s\) and losing to everyone else. A path starting at \(v\) then has exactly \(s\) choices. For \(s>0\), \(B\) is strong, as the chain with its extremal reversal is strong and \(v\) has both an incoming and an outgoing arc. The activated boards above are also strong: the crossed connector returns from \(B\) to \(A\), and the other cross arcs go forward.

Thus **every even subtraction \(2s>0\) is realized by a single internal reversal** between strong tournaments of order \(O(\log(s+1))\), with a physical activation that keeps the same subtraction switched off before crossing. In particular the forbidden ordinary counts 7 and 21 are both perfectly possible *at a marked endpoint*. The switch turns them into exact subtractions 14 and 42, for example \(713\to699\) and \(6369\to6327\). What remains for [Chan–Pak](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17) is exact control of the baseline \(H(B)+L_B(v)\) simultaneously with \(S_v(B)\). For example to hit \(N=9[H(B)+L_B(v)]-S_v(B)\), it is easy to impose \(S_v(B)\equiv-N\bmod9\), but the quotient equality is still unproved.

## Every positive count in binary digraphs, and where conversion loses it

Take \(k\) transitively ordered vertices and one apex \(z\). Every chain vertex beats \(z\); in addition \(z\) beats the chain sites indicated by a \(k\)-bit word \(b_1\ldots b_k\). The only nontournament pairs are the selected bidirectional contacts. A spanning path puts an increasing subset before \(z\) and its increasing complement after \(z\). There is one path with \(z\) last. If the first vertex after \(z\) is site \(i\), that contact must be selected, all preceding sites go before \(z\), and the \(k-i\) later sites are freely assigned. Thus the count is exactly
\[
                          1+\sum_{i=1}^k b_i 2^{k-i}.
\]
This gives a bijection between words and heights \(1,\ldots,2^k\) in the fixed marked family. Every positive odd or even height \(N\) occurs in order \(1+\lceil\log_2N\rceil\), with the empty chain handling \(N=1\). This classifies the heights of this canonical family, not all binary digraphs at those heights.

To convert this board to a tournament, retain \(z\to i\) at selected sites and remove \(i\to z\) there. All the after-\(z\) subsets are now coupled to the before-\(z\) endpoint. Let \(U\) be the binary value of the word. The resulting total is \(1+F(U)\), where \(F\) sums \(2^{j-i-1}\) over all inversions \(b_i=1,b_j=0\) with \(i<j\), plus one more for every adjacent descent 10. To count directly, a path using both sides of \(z\) has first after-\(z\) site \(i\) with bit 1 and last before-\(z\) site \(j\) with bit 0. For \(i<j\) exactly the \(j-i-1\) intervening sites are free. For \(j<i\) the cut is consecutive and contributes one per ascent 01. Together with the two possible extrema \(z\) first or last, those ascent contributions total one plus the number of descents. In particular the old freely chosen subsets cannot simply be preserved by this tournament normalization: it changes an independent binary sum into an interacting pair sum. The marked-endpoint binary construction above preserves the independent powers of two, suggesting that endpoint ports are a less lossy encoding than total-count normalization.
