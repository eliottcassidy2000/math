# Joint seven-adic selector at the second gap

The two independently growable blocks also supply two genuinely independent arithmetic controls. This refines the paired exact families in RECURSION_AND_ARITHMETIC.md, and does not assert arbitrary absolute height.

Fix a0 in {0,1,2}; write a=a0+3i,b=2+3j with i,j≥0, x0=2^a0, X=x0·8^i,Y=4·8^j. Both coordinates of
\[
 F(i,j)=\left(\frac{H_-(a,b)-(54x_0+7)}7,\quad \frac{H_+(a,b)}7\right)
\]
are integral. For all k≥1, the reduction of F from (Z/7^k)^2 to itself is bijective. Thus we may prescribe H_− at every finer address within its fixed mod-7 class, and the sevenfold quotient of H_+ at every finer address independently, using physical boards on both sides of the marked switch.

Proof: 8^(7^k)≡1+7^(k+1) mod 7^(k+2) by induction or LTE. Increasing i,j by 7^k u,7^k v with u,v in {0,…,6} changes the normalized readings, modulo 7^(k+1), by 7^k times the matrix
\[
  \begin{pmatrix}5x_0&6x_0+1\\0&x_0+1\end{pmatrix}
\]
on (u,v). Indeed X≡x0 and Y≡4 mod7, and the unnormalized increments from varying a,b have derivatives ((12Y+6)X,(12X+2)Y) and ((16Y+6)X,(16X+2)Y). The same digit calculation works at k=0 modulo 7 for the initial lift. Since x0 is 1,2,4, both diagonal entries are nonzero. Each pair of target digits chooses exactly one pair of new physical exponent digits, even after freezing all earlier digits. The table of 7^6 pairs is not needed for the induction, but a direct test through k=3 confirmed all 117,649 pairs for each a0.

The construction preserves signed local independence at arbitrary seven-adic precision, but the smallest nonnegative exponent choices can grow like 7^k. A prescribed absolute target is not automatically reached when the residue is reached. The missing all-height step is a height-constrained choice of the core or of the growth axes, not higher precision on this same fixed board.
