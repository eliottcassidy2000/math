# Spending an even residual with one exact protected gain

Builds on the [capped binary-tail selector](../chanpak_fixed_width_from_below_20261202/README.md). There is an exact obstruction to keeping both original gain readings in this rail: they uniquely determine the entire tail, even if the motif may move. Dropping just one equality, while keeping both physical marked edits and their commutation with the core flip, gives an explicit residual construction. It spends **any prescribed even gap** on a suitable base board in at most six apex-arc reversals and changes the unpinned gain by the same constant, \(-414\). It does not spend that gap at an arbitrary given starting height.

## Challenge the two-guard assumption: the measurements already encode the board

Use the [eight-vertex core](../chanpak_modular_complete_protected_bridge_20261202/README.md) with tail height
\[
 P(U)=37+71U+23(F(U)+(U\bmod2)).
\]
Keep an interior 0010 motif. Let X be the integer of the prefix to its left (positive, with no leading zeros), j the number of digits on the right, and Y the integer of the *reversed complement* of that j-digit suffix, padded to j bits. Write \(B=2^j\). The complete tail is
\[
 U=(16X+3)B-1-\operatorname{rev}_j(Y).
\]
The signed gains \(G_A,G_B\) of toggling the outer two motif bits and swapping its inner 01 to 10 are
\[
 G_A=639B+23\{9(Y-X)+(Y\bmod2)-(X\bmod2)\},\qquad
 G_B=142B+46(1+X+Y).
\]
These follow either by summing the changes from each comparison or by splitting the inversion sum at the motif:
\[
 F(U)=F(X)+F(Y)+16XY+11X+2Y+2+(X\bmod2).
\]
The 16 is the product of the two flank weights across the four pins. The 11, 2, and parity term are the three possible motif-side contacts and the immediate-neighbor correction. In particular
\[
 9G_B-2G_A-414=828X-46\{(Y\bmod2)-(X\bmod2)\}.
\]
Thus nearest-integer division by 828 gives X uniquely. Now \(G_B-46(1+X)\) lies between \(142B\) and \(188B-46\); the intervals for distinct powers of two B do not meet. This gives j and then Y, completely reconstructing U. **There is no nonzero residual edit within this exact core-and-motif rail that keeps both numerical gains**, even if different widths and motif locations are permitted. This is an information obstruction, not a search limitation.

For the example cap \(1,000,000,001\), the exact inverse of the [entire unprotected rail](../chanpak_modular_complete_protected_bridge_20261202/README.md#absolute-inverse-within-the-new-family) returns no tail at all. The 4,672 shortfall in the capped example therefore cannot be closed at that target by any choice of digits in this particular core, even if both gains are relaxed.

## Vary the axioms: hold one gain and allow a fixed drift on the other

Fix j, take X=2Z even and Y positive even, and replace
\[
 (X,Y)\longmapsto(X+1,Y-1).
\]
This exact carry leaves \(G_B\) unchanged and changes \(G_A\) by \(-414\). The binary prefix flips just its last bit, and the right side flips its first \(t+1\) bits for \(t=v_2(Y)\), so the operation uses \(t+2\) distinct actual arc reversals, disjoint from both motif moves and from the core. The two endpoints keep the motif, and its moves are still independent at both endpoints. The core arc still raises the count by two on every corner. The gain B and the residual edit commute in height as well.

Take \(t\in\{1,2,4\}\), \(Y=(2k+1)2^t\), and sufficiently large j that \(Y<B/2\). The last tail bit stays 1. In replacing Y by Y−1 the reversal changes by \(3B/2^{t+1}-B\); therefore the change in U is
\[
 V=(15\cdot2^{t+1}+3)2^{j-t-1}.
\]
If the desired signed even height change is \(R\), the exact equation for Z is
\[
 33Z+(Z\bmod2)
  =(30\cdot2^t+3)k+(k\bmod2)+15\cdot2^t-6+\frac{71V-R}{23}.
\]
For verification, \(F(2Z+1)-F(2Z)=-Z-(Z\bmod2)\). Also by iterating the even recurrence,
\[
 F(Y)-F(Y-1)=(2^{t+1}-3)k+2^t-(k\bmod2).
\]
Substitution in the seam expression yields the displayed equation; it is an ordinary integer equality, not only a modular test.

This equation is solvable for every even R:
1. First require \(71V\equiv R\bmod23\). For \(t=1,2,4\) the coefficients of \(2^{j-t-1}\) in 71V modulo 23 are 11, 16, 0, respectively. Since 2 has order 11 modulo 23, these cover nonsquares, nonzero squares, and zero as j varies (11 is a nonsquare and 16 a square). Choose an admissible j as large as needed.
2. The right side, written \(N(k)\), must be 0 or 34 mod 66, so that \(Z=(N-\varepsilon)/33\) has parity \(\varepsilon\), given by 0 or 1 respectively. The constant part of \(N\) is even once \(j\ge t+2\). The coefficient \(a_t=30\cdot2^t+3\) is odd and divisible by three. Changing k from even to odd shifts its residue modulo six by \(a_t+1\equiv4\). One of the two parities therefore makes \(N\equiv0\) or 4 mod 6. For that parity, varying k among eleven choices covers its complete residue class modulo 66, since \(\gcd(2a_t,66)=6\).
3. Consequently one can take \(0\le k\le21\); Y stays bounded independently of R and j. Choose j large so Z is positive. This produces infinitely many solutions for each R. Choosing \(B\) within a fixed factor of \(|R|+2048\) suffices, with absolute constants, giving base height \(O((|R|+1)^2)\). All widths are positive and X→X+1 does not change the width because X is even.

For the earlier residual **4,672**, one example has \(X=374,Y=20,j=7\), with \(U=766315\) and \(U'=768283\). Four arc reversals change **57,261,989 → 57,266,661**, holding \(G_B=36,346\) fixed and changing \(G_A=8,514\) to 8,100. Each of the two starts still supports its own unchanged core +2 flip. This example is **not** a repair of the original billion-height cap, since the base is different.

## What the archive suggested and what survived

* The [Pollock fixed-moment gap](../pollock_universal_gap_congruences_20261129/README.md) treats the residual and guard equalities as different coordinates. Here trying both equalities instead revealed a reconstruction map; loosening one coordinate gave a literal, controlled physical carry.
* The [Zeckendorf carry and summand/multiplicand separation](../area840_zeckendorf_operation_strands_20261201/README.md) suggested tracking the actual carry length rather than treating all suffixes as one congruence class. The three valuations \(v_2(Y)=1,2,4\) are exactly what removes the missing residue classes in the signed residual equation.
* The [Moore branch-erasure inverse](../moore57_exact_branch_erasure_20261201/README.md) makes the hidden assumption explicit: a guard intended to preserve useful information may already determine the purportedly free coordinates. This is an analogy of reconstruction; no Moore result is used to prove the digit identity.
* The [reflection rectangle](../reflection_protected_gain_rectangle_20261202/README.md) shows that independent physical moves can be arranged by interleaving supports. The rigidity result here explains why that alone cannot leave a third free height coordinate under the same two readings. The next construction needs a different core signature or a genuinely different pair of guards, not a larger copy of the old suffix.

Replay: node replay.js verifies the two formulas and rigidity inverse on small words, the exact exclusion at the previous cap, and the signed residual transfer on 301 tested gaps and the displayed examples. The physical board follows from the original core cut identity; the replay does not subset-enumerate the largest tournaments.
