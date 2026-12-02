# Reflected guards with an exact residual direction

The [previous rigidity result](../chanpak_residual_one_guard_rigidity_20261202/README.md) concerns the asymmetric 0010 motif, not the eight-vertex core. Keep the [same core and its +2 arc](../chanpak_modular_complete_protected_bridge_20261202/README.md), but replace its two apex-row moves by the reflected swaps
\[
 1100\xrightarrow{A}0101,\qquad
 1100\xrightarrow{G}1010,\qquad
 1100\xrightarrow{AG}0011.
\]
These are two disjoint pairs of real apex contacts. Both gains are nonzero, their mixed gain is zero, and the separate inner +2 arc is still independent of both. All eight corners have one spanning directed cycle. We prove that **every signed even residual** is the translation of this entire cube, with the identical three physical move supports and identical gains, by changing no more than 29 other contacts. The starting height is free, not prescribed.

## The two guards share a projection

Let the left prefix be the integer \(X\ge1\), and let \(Y\) be the reverse-complement of the \(j\)-bit suffix. Put \(B=2^j,\ S=X+Y\). For the four middle words with integers \(c=12,5,10,3\), the complete binary row is
\[
 U_c=(16X+c+1)B-1-\operatorname{rev}_jY.
\]
Read the old cut formula as \(P(U)=37+71U+23(F(U)+(U\bmod2))\). The recurrence for \(F\) counts every 1-before-0 pair with weight \(2^{e-1}\) at distance \(e\), and one extra at distance 1. Within the suffix its value is \(F(Y)\) by reflection plus complement. Each middle word is likewise fixed by reflection plus complement, so its two interactions with the exterior give \(cX+cY\); the left-right interaction is \(16XY\). The adjacent boundary corrections contribute \((X\bmod2)\) if the middle begins with zero and \((Y\bmod2)\) if it ends with one. The four values of \(F(c)\) are \(10,2,8,0\). Subtracting the base at \(c=12\) yields
\[
 g_A=-497B-161S-184+23((X\bmod2)+(Y\bmod2)),\qquad
 g_G=-142B-46(S+1).
\]
The joint gain is their sum, either by the same four-word table or by pairing the two equal distance-1 and distance-2 weights on each side. The rightmost bit of the complete row is unedited by both.

This is a projection rather than merely a coincidence of two outputs. On an odd-sum fibre the two exact readings are proportional: \(g_A-\tfrac72 g_G=0\). More generally the difference is \(23((X\bmod2)+(Y\bmod2)-1)\), so off this fibre the two guards can distinguish a parity channel but not the second flank coordinate. The two actual moves remain disjoint and commute even when the numerical readings are proportional. In particular they do not see \(D=X-Y\), and the height contains the term \(16XY=4(S^2-D^2)\) in \(F(U)\). The readings on this fibre encode only \(142B+46(S+1)\). This is the opposite of the old two-coordinate inverse.

For a literal 3–4–5 chart, \(2(X^2+Y^2)=S^2+D^2\): choose \(X=7,Y=1\), so the legs \((|D|,S)=(6,8)\) have hypotenuse \(10\). At width \(j=2\) go to \(X=5,Y=3\), keeping the leg 8 and changing the other leg from 6 to 2. Both parities also stay fixed. The bottom counts are **40,361 and 34,169** with identical signed guards **−3,414 and −982** and the same separate **+2**. Direct subset DP verifies all sixteen corresponding tournaments and their cycle counts.

## Exact carry, not a modular hit

On the odd-sum fibre use
\[
 X=4w+1,\quad Y=(2k+1)2^t<2^{j-1},\qquad (X,Y)\longmapsto(X+1,Y-1).
\]
The prefix change flips two bits and does not change its length. The suffix change flips \(t+1\) bits, so all changes avoid the four middle sites. The parity sum is one on both sides. Write
\[
 V=(15\cdot 2^{t+1}+3)2^{j-t-1}.
\]
Reversing the carry gives precisely \(\Delta U_{12}=V\); since both \(Y\)'s have leading bit zero the lowest bit of \(U\) is one on both sides. On the base middle word,
\[
 F(U_{12})=F(X)+F(Y)+16XY+12(X+Y)+10 .
\]
The recurrence gives \(F(X+1)-F(X)=w+2-(w\bmod2)\) and
\(F(Y-1)-F(Y)=(3-2^{t+1})k+(k\bmod2)-2^t\).
Therefore, for any desired signed even \(R\), the exact equation is
\[
 63w+(w\bmod2)=(30\cdot 2^t+3)k+(k\bmod2)+15\cdot2^t-30+(71V-R)/23.
\]
First select \(t=2,6,26\) according as \(R\bmod23\) is a nonzero square, nonsquare, or zero. The three coefficients \(15\cdot2^{t+1}+3\) modulo 23 are \(8,14,0\); 71 is a square modulo 23 and the powers of 2 are exactly its nonzero squares. Choose \(j\) in an allowed residue class modulo 11, as large as necessary. Denote the right-hand side by \(C(k)\) and \(a=30\cdot2^t+3\). We have \(\gcd(2a,126)=6\). The even number \(C(0)\) or its translate \(C(1)=C(0)+a+1\equiv C(0)+4\bmod6\) is \(0\) or \(4\bmod6\). Varying \(k\) within that parity therefore solves \(C(k)\equiv0\) or \(64\bmod126\), with \(0\le k<42\). For large enough \(j\), \(Y\) fits below \(2^{j-1}\), \(C(k)\ge0\), and \(w=(C(k)-p)/63\), with \(p=0\) or \(1\) accordingly, is an integer of the required parity. This gives infinitely many bases, with at least one of height \(O((|R|+1)^2)\): take \(2^j=O(|R|+1)\) with a sufficiently large absolute constant and \(w=O(2^j+|R|)\). The same residual shifts every corner, since all three guard gains stay unchanged.

Example: \(R=2\) starts at **15,451,788,427**, uses five changed apex contacts, and keeps signed gains −2,086,574 and −596,164. This is different from changing the independent inner +2 arc: the alternate board retains it too. For \(R=4,672\), the certificate starts at 235,263,781,147,853, not at the earlier billion-scale base. No assertion is made about hitting a prescribed absolute target, and in particular this does not solve Chan–Pak. It removes the need to choose between adjusting a residual and preserving both literal measurements, provided the start is allowed to move.
