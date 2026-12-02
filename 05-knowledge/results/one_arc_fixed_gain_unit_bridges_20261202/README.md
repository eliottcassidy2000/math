# A repeatable one-arc +2 bridge with two fixed tournament move masks

2026-12-02. This strengthens the [17-vertex adaptive bridge](../parallel_gain_rectangles_unit_anchor_20261202/README.md): a single shared arc raises all four corners by two, and explicit bilateral padding preserves this property. The absolute targets are infinite but sparse. There is an exact inverse for membership in this family, not a solution to Chan–Pak.

## The core

An ordered spine runs from 0 to 8, and bit i of the mask means the apex beats i. Start at 211. Let A=144 (sites 4,7), B=96 (5,6), and C=16 (4), acting by XOR. In order 00,10,01,11 for A,B the core is
\[
\begin{array}{c|r|r}
 &\text{masks}&\text{Hamiltonian paths}\\
C=0&(211,67,179,35)&(241,339,269,367)\\
C=1&(195,83,163,51)&(243,341,271,369).
\end{array}
\]
All eight tournaments have a unique Hamiltonian cycle: starting at the apex, the path through the spine must be its entire increasing order, whose first and last contacts close the cycle. The [Grinberg–Stanley formula](https://arxiv.org/abs/2307.05569) gives \(H=1+\sum_{i<j}x_i(1-x_j)w(j-i)\) because there is a shared apex for every cycle. Here \(w(1)=2\) and \(w(d)=2^{d-1}\) for \(d\ge2\). This verifies the table. Alternatively the interaction between A,B vanishes: all their pairwise distances are one or two, and B is a swap with zero sum. B's contribution to the first difference at site 4 vanishes for the same reason. A exchanges the setting at site 4 while changing its un-oriented slope by four through site 7. The two changes compensate, leaving the same +2 effect.

The exact replay directly counts Hamiltonian paths and cycles and also searches all fixed interior XOR masks A,B and single-bit C at orders through 10. It requires C outside the span of A,B, +2 at every C edge, independent nonzero gains for A,B, and endpoint bits 1,0. The first match is at order 10, with 16 oriented-start witnesses when A,B are unordered. This is not a minimum for arbitrary tournaments.

## Symmetric padding and its exact inverse

Prepend the digits of \(U>0\) in most-significant-first order; append their reverse complement. Let \(U=0\) denote no padding. Use \(F(U)\) for the weighted inversion sum of the prepended word alone, with \(F(0)=0\), and let \(r(x)\) reverse the nine bits of core x. A direct decomposition by the endpoints of the inversion gives
\[
 H_U(x)=H(x)+2F(U)+512U^2+U(511-x+r(x)).
\]
For clarity: the left and right flanks each contribute \(F(U)\). Between the two flanks the separated weights factor and give \(512U^2\). The left flank to the core contributes \(U(511-x)\) and the core to the right flank contributes \(Ur(x)\). Neither boundary has a distance-one correction: the core begins in 1 and ends in 0. The same is true if the two flanks are chosen independently, with right zero digits read in mirrored order as the integer V. Then the cross term is \(512UV\) and the two linear terms are \(U(511-x)+Vr(x)\). Consequently the C gain at the base corner is \(2+16(U-V)\); exact +2 **forces U=V** in this padded-core scheme. This explains the loss of a second independent parameter.

Site 4 is the fixed point of nine-bit reversal, so C does not change the extension terms for mirror-complement flanks, even after A or B. The protected gains across each bridge are
\[
 G_A=98+126U,\qquad G_B=28+36U.
\]
The lower start is \(P(U)=512U^2+706U+241+2F(U)\); the upper start is \(P(U)+2\). The ratio of the two gains remains 7:2. They vary from bridge to bridge, not across it. The weighted inversion sum has a digit recurrence:
\[
 F(2U)=F(U)+U+(U\bmod2),\qquad F(2U+1)=F(U).
\]
Appending 1 adds no inversion; appending 0 adds U in binary positional weights plus the distance-one correction if the old last bit was 1. For a k-digit word \(0\le F(U)\le\sum_{d=1}^{k-1}(k-d)w(d)=2^k-2\le2U-2\).

For a prescribed odd integer H, handle the eight unpadded heights by lookup. For all \(U\ge1\), every one of the eight heights \(P(U)+s\), with \(s\) selected from
\[
 \{0,G_A,G_B,G_A+G_B\}+\{0,2\},
\]
satisfies \(32U+22\le\sqrt{2H}<32U+32\). Indeed \(P(U)-(32U+22)^2/2=2U-1+2F(U)>0\); the largest increment is \(128+162U\), well within the difference from \((32U+32)^2/2\). Thus the candidate is exactly \(U=\lfloor(\operatorname{isqrt}(2H)-22)/32\rfloor\). If it is positive, compute F by its digit recurrence and check the eight listed values. The bands for different U are disjoint, and the eight heights in each band are distinct. The number of starting lower heights at most X is \(\sqrt{X/512}+O(1)\), and counting all eight corners gives \(8\sqrt{X/512}+O(1)\). This is an efficient inverse for a specific sparse set, not a selector for all odds.

## Why overlap matters, and the sign clock

Suppose C at p and two two-contact edits are all disjoint, and require all their mixed responses to vanish. Each two-contact edit must switch opposite signs at two positions of equal weight from p: either a mirror pair or a pair within signed distances −2,−1,1,2. Two distinct mirror radii r<s produce a mixed term of magnitude \(2|w(s-r)-w(s+r)|>0\). For a mirror pair at radius s≥3 and a pair in the four near sites, \(x\mapsto w(s+x)-w(s-x)\) is strictly increasing on the four near offsets, so the interaction cannot vanish. For two pairs in those four sites, the three possible matchings give nonzero interaction magnitudes 2, 6, 4. Thus disjoint two-contact moves cannot do this job on one apex row. This is why the shared bit in the example is structural.

Odd U gives P(U)≡3 mod 4 and both gains divisible by four. Hence all lower corners take the \(9/4\) branch of the positive shortcut Collatz rule over two steps while the upper corners take the \(3/4\) branch; the minus rule switches the assignments. For U=1 the lower and upper starts are 1459 and 1461 and the gains are (224,64). The slope statement is about the numerical images, not tournament realizability of those images. The [BSD rank stencil](../bsd_local_disk_rank_stencil_20261202/README.md) still reads analytic rather than algebraic rank. These particular gain pairs lie on one line, so this baseline-preserving family does not replace the independent two-channel compiler for arbitrary integers.

Replay: node replay.js checks independent paths and cycles on all eight boards for U=0,1, computes the finite minimality census, and checks the padding, inverse, and Collatz fork exactly.
