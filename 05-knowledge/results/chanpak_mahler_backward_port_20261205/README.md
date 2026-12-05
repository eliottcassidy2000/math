# A backward Mahler-type selector on a real Chan–Pak switch

**What is selected exactly:** a signed difference of two actual four-arc tournament gains, on one common layout. The correction has a target-first inverse, a proved retreat, and free contacts remaining after the target is imposed. **What is not selected yet:** the absolute path count of one endpoint. Distinct boards at the same response value can have different baselines. See the original [Chan–Pak range conjecture](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17).

## Why 3/2 is literally present

Take a core on \(a,P,Q_1,\dots,Q_k,b\), with all arcs from an earlier named block to a later one except \(b\to a\). Inside the prefix block P and each tail block \(Q_j\), arbitrary tournaments are allowed. Add an apex \(v\); write \(x_i=1\) if v beats vertex i. For any pair i,j of core vertices, the coefficient of \(-x_i x_j\) in \(H(v+\mathrm{core})\) is the sum \(W_{ij}\) of the two ordered two-cover counts with one path ending at i and one starting at j, or the reverse. To see this, a Hamilton path with v internal splits into two paths, whose contacts require \((1-x_i)x_j\). End appearances of v only contribute linear terms.

For a block D let \(h(D)\) count its Hamilton paths, with \(h(\varnothing)=1\); let \(S_i(D),E_i(D)\) count paths starting or ending at i. Let \(q_r(D)\) count ordered r-tuples of paths of disjoint vertex sets that cover D, with empty paths allowed. The exposed prefix data for i are
\[
\beta_i=\sum_{U\ni i}S_i(U)h(P\setminus U),\quad
\gamma_i=\sum_{U\ni i}E_i(U)h(P\setminus U),\quad
\delta_i=\sum_{U\ni i}S_i(U)q_2(P\setminus U),\quad E_i(P).
\]
If all \(Q_j\) are singletons, and \(j=1,\ldots,k\) labels a tail position, the mixed coefficient is
\[
W_{ij}=\beta_i 2^{j-1}
+2\gamma_i2^{k-j}
+2\delta_i3^{j-1}2^{k-j}
+\mathbf1_{j=1}E_i(P).
\]
The last term is the case where the first path ends in P, the second starts at the first tail vertex, and no path uses the back arc. For the reversed assignment of endpoints without a back arc, all earlier tail pieces may go into either path, and later ones can go only into the path starting in P. That is the beta term. When the marked path ending in P or starting at j uses \(b\to a\), splitting the side before b and the side after a gives the two gamma terms: before j only one path piece is available, after j there are two. The remaining two cases have one path ending at j and another starting in P, with the back arc in either. They give the delta term: **before j there are three places to put a vertex; after j there are two**. This proves the \(3/2\) progression, without relying on an observed fit.

For general tail blocks \(Q_j\), replace each unmarked entire-block assignment count by its corresponding \(q_r(Q_j)\). For the delta term the local block at j contributes
\[
D_{Q_j}(w)=\sum_{U\ni w} E_w(U)q_2(Q_j\setminus U)
\]
when the queried tail contact is w. The resulting delta term is \(2\delta_i D_{Q_j}(w)\prod_{\ell<j} q_3(Q_\ell)\prod_{\ell>j}q_2(Q_\ell)\). The other cases still factor the same prefix coefficients \(\beta,\gamma,E(P)\), because the endpoint in the prefix has precisely the same assignments there. This observation is what permits a fixed cleanup switch to work with an arbitrary bank of tail blocks.

## A physical filter cancels three unwanted channels

Use eight prefix vertices with outgoing bitmasks
\[
(116,101,248,163,42,64,152,51)
\]
(bit \(j\) of row i denotes \(i\to j\)). Flip the comparison of the apex with prefix vertices \(0,1,3,7\). Their initial bit changes in full prefix order are
\[
\sigma=(1,-1,0,1,0,0,0,-1).
\]
The replay gives
\[
\sigma\cdot(\beta,\gamma,\delta,E)=(0,0,12,0).
\]
This is four actual arc reversals; no fictitious two-way arc is left in the board. Denote the gain after all four reversals by \(\Delta(x)\) when the tail contact row is x. The terms quadratic in free tail bits cancel in this difference. Its constant and all prefix-only terms also cancel in \(\Delta(x)-\Delta(y)\). By the identities above the exact joint response, for arbitrary tail blocks, is
\[
\Delta(x)-\Delta(y)=-24\sum_{j=1}^k\!
 \left[\sum_{w\in Q_j} D_{Q_j}(w)(x_w-y_w)\right]
 \prod_{\ell<j} q_3(Q_\ell)\prod_{\ell>j}q_2(Q_\ell).
\]
The signs \(x_w-y_w\in\{-1,0,1\}\) have a literal realization: the first board wins the contact, the second does, or both agree. In particular with singleton blocks the response divided by \(-24\) is a sum of balanced digits times \(2^{k-j}3^{j-1}\). Two successive steps of these weights scale by \(9/4\), the *literal* coefficient ratio here, not a matrix complexity theorem.

## A complete backward selector for the balanced 3/2 reading

Given \(R\) with \(|R|<2^k\), choose the unique \(e\in\{-1,0,1\}\) such that \(R-e\,2^{k-1}\equiv0\bmod3\). The next target is
\[
R'=(R-e\,2^{k-1})/3.
\]
It is an integer and \(|R'|<2^{k-1}\). Repeat to obtain a signed response with exactly the given R. The range is sharp: the \(3^k\) words give distinct residues mod \(3^k\), while the all-negative address represents \(2^k-3^k\). Thus \(2^k\) is absent even though every smaller magnitude works. This is the backward division that the old fixed \(23+4m\) fork did not supply. It acts on the **response**, not yet on the starting height.

[Mahler's original problem](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/6416420BFE33A5DDC3DAB6EA358C2B0B/S1446788700005371a.pdf/div-class-title-an-unsolved-problem-on-the-powers-of-3-2-a-href-fn01-ref-type-fn-a-div.pdf) asks for a real seed with all fractional parts of its forward \(3/2\) orbit below \(1/2\). There the same seed must survive every level; here the residue fixes a digit and the residual strictly retreats. Neither statement implies the other. [The earlier physical 23-fork](https://github.com/eliottcassidy2000/math/blob/921b68781d1425ab25630ce7137f2a9502839246/05-knowledge/results/chanpak_single_arc_offset_fork_20261205/README.md) supplied the right affine slopes, but its growing parameters hit a thin set of absolute heights.

## An enlarged tail keeps spare controls at every step

Use the same fixed prefix, now with repeated **seven-vertex** tail block of masks \((42,32,27,2,43,12,63)\). Exact subset DP gives
\[
q_2=432=27\cdot16,\qquad q_3=4293=27\cdot159,\qquad
D/3=(180,305,111,317,129,173,72).
\]
The signed digit set is the 7-coordinate sum of the last row with signs in \(\{-1,0,1\}\). It contains every integer in \([-81,81]\) and every residue mod 159 has a representative with absolute value at most 79. More importantly, allowing absolute value at most **723**, every residue has at least **57 actual paired contact choices**, and one choice with at least **three zero-sign slots**. In each zero-sign slot both boards can win or both can lose, an independent spare bit while keeping the digit fixed. These are finite exhaustive facts about one seven-vertex block.

Given \(|R|\le81\cdot16^{k-1}\), at each nonterminal step choose *any* of the legal paired choices with normalized digit \(d\equiv R(16^{k-1})^{-1}\bmod159\), \(|d|\le723\). Form \(R'=(R-d16^{k-1})/159\). The new bound holds because \(16(81+723)\le81\cdot159\). Finish with a terminal digit of size \(\le81\). Thus every prescribed R in the interval is realized as the joint response divided by \(-72\cdot27^{k-1}\), with at least \(57^{k-1}\) actual contact-pair receipts. A selected branch can keep at least \(3(k-1)\) independently adjustable common bits while preserving the prescribed response. The replay also gives actual bits for \(R=160626866400\) using nine blocks.

The leftover bits are not merely relabeling. On one block, masks x=13, y=50 give joint response \(-72\). Reversing the shared comparison at tail position 6 in **both** boards preserves it. On the first board the baseline changes from 65,239,311 to 68,544,903. These are independently counted literal boards, not counterfactual endpoint weights.

## The decisive next test

Build the exchange graph **inside one certified response**, using only the spare common bits and alternate residue representatives that keep the final residual legal. The goal is a component whose actual starting-height intervals overlap, as in the earlier [exchange-connected selector criterion](https://github.com/eliottcassidy2000/math/commit/bbd0220d4828b9fe7b5ff85db4470a23c6c73e41). The replacement for “some modular gate probably lands” is now precise: the response part retreats exactly from any requested R, while a large bank of separate physical choices remains for the height part. The current example also shows why this is not solved yet: one spare comparison can move a baseline by millions rather than by two. The hard remaining bound is on gaps in the *starting heights* of this retained family.
