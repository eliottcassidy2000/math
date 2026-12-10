# The first binary six-direction rank defect is a cubic-subfield circuit

2026-12-10 · ramanujan. **PROVED** for the equally spaced three-digit blocks specified below. This is a geometric explanation and exact count of those blocks, not a classification of all six-direction degree blocks or their integral lifts.

Let \(K=\mathbb F_Q\) with \(Q=2^e\), \(L=\mathbb F_{Q^3}\), and choose six directions \(0,\infty\) and a set \(S\subset L^\times\) of four distinct slopes. Normalize \(1\in S\). In the degree \(1+Q+Q^2\) block of the incidence matrix, remove the two pure-variable pivots. The remaining rank is exactly
\[
                    \dim_K\left\langle(x,x^{Q+1}):x\in S\right\rangle
                    \quad\text{in }L\oplus L.
\]
The same answer holds at every binary Frobenius rotation of this three-digit block. The subfield-span cases are:

* If \(\dim_K\langle S\rangle=1\), the residual rank is 2.
* If \(\dim_K\langle S\rangle=2\), the residual rank is 3 exactly when four of the five points \(S\cup\{0\}\) are collinear in that \(K\)-plane; otherwise it is 4.
* If \(\dim_K\langle S\rangle=3\), name \(S=(x_1,x_2,x_3,x_4)\) with the first three a \(K\)-basis and write \(x_4=a x_1+b x_2+c x_3\). The residual rank is 3 exactly when
  \[
                  a x_1^{Q+1}+b x_2^{Q+1}+c x_3^{Q+1}+x_4^{Q+1}=0.
  \]
  In that case \(abc\ne0\) and \(a+b+c\ne1\). Otherwise the residual rank is 4.

Among normalized unordered slope sets \(S\) containing 1, the exact counts of residual rank less than 4, by the three span types, are respectively
\[
 \binom{Q-2}{3},\qquad
 (Q+1)\left[\binom{Q-2}{2}(Q^2-Q)+2Q\binom{Q-1}{3}\right],\qquad
 \frac{(Q-2)(Q^2-2Q+2)Q(Q^2-1)}6.
\]
The binomial convention is zero when the upper argument is smaller than the lower one.

## The graph of a quadratic map

In the [degree decomposition](affine_five_direction_joint_subfield_prank_20261210.md), the surviving interior exponents of \(1+Q+Q^2\) are the three singleton powers and the three sums of two. They are exactly the conjugate coordinates of \(x\) and \(x^{Q+1}\). Passing from conjugate coordinates to a fixed \(K\)-basis preserves rank: the Moore matrix of a basis of \(L/K\) is invertible, since a nonzero \(Q\)-linearized polynomial of degree at most \(Q^2\) cannot vanish on all of \(L\). This proves the graph description. Frobenius rotates the three exponents and raises all matrix entries to the corresponding power, preserving rank.

On a \(K\)-line, the two output pieces scale by the first and second powers of the line parameter; at least two distinct nonzero parameters give rank 2. On a \(K\)-plane with basis \(x,y\), the quadratic coordinates span all homogeneous quadratics in the two \(K\)-coordinates. To see this, set \(z=y/x\notin K\). Its three conjugates \(z_i\) are distinct because \([L:K]=3\). Up to nonzero row scalings, the coefficients of the three pair products in the conjugate coordinates are the rows \((1,z_i+z_j,z_i z_j)\). Subtracting two pairs of rows gives two independent rows with first coordinate zero, because their remaining coordinate ratios are distinct \(z_i\); hence the three rows are independent.

The rank on four nonzero plane points is therefore the rank of all degree-at-most-two functions on the five points including 0, minus one for the constant. Five distinct plane points give five independent evaluation rows unless four are collinear. Indeed, if there are no four collinear, for each target point pair the other four so that neither joining line contains the target: the forbidden pairs are the groups of others on lines through it, each group of size at most two. The product of the two line equations separates the target. If four are collinear, restriction to that line has rank 3 and the fifth point off the line adds one. Counting the bad planes: there are \(Q+1\) planes containing 1. In each plane, if the four collinear points include 0 and 1, choose two other nonzero line points and one off-line point. If they include 0 but not 1, choose one of \(Q\) lines through 0 not containing 1 and three nonzero points on it. If they omit 0, choose one of \(Q\) affine lines through 1 not containing 0 and three other points. The bad line is unique, and the chosen set spans one plane. This gives the second count.

## Why a full-span circuit has an orthogonal-group count

For the full-span case write \(v=(a,b,c)^{\mathsf T}\) and \(M=\operatorname{diag}(a,b,c)+vv^{\mathsf T}\). If \(N\) is the conjugate-coordinate matrix of the basis \(x_1,x_2,x_3\), the three quadratic moment equations are exactly that \(NMN^{\mathsf T}\) is diagonal. By Galois symmetry the entries of that diagonal are \(\beta,\beta^Q,\beta^{Q^2}\) for some \(\beta\in L\). The matrix \(M\) cannot be zero: vanishing off-diagonal entries of \(M\) itself would force \(v\) to have at most one nonzero coordinate, and vanishing diagonal entries would then give \(x_4=0\) or duplicate one of the first three slopes. Hence \(\beta\ne0\) and \(M\) is invertible. This forces \(abc\ne0\) (a zero coordinate gives a zero row), and the determinant lemma gives \(1+a+b+c\ne0\). In particular any three of the four slopes in a full-span circuit are independent.

Conversely fix any such coefficient triple and any \(\beta\ne0\). In a fixed \(K\)-basis with Moore matrix \(N_0\), the matrix \(N_0^{-1}\operatorname{diag}(\beta,\beta^Q,\beta^{Q^2})N_0^{-\mathsf T}\) is a nondegenerate symmetric matrix over \(K\): Frobenius cycles its conjugate-coordinate rows before pulling back. It is congruent to \(M\). Here is the count of congruences. For any nondegenerate symmetric form \(B\) on \(K^3\), the functional \(\sqrt{B(x,x)}\) is \(K\)-linear and nonzero; represent it as \(B(w,x)\). Then \(B(w,w)\) is 0 or 1. If it were zero, the alternating plane \(w^\perp\) would have one-dimensional radical, impossible. Thus \(B(w,w)=1\), and its complement is a nondegenerate alternating plane. This gives one congruence class of nondegenerate symmetric forms and isometry group of order \(|\operatorname{Sp}(2,K)|=Q(Q^2-1)\), by choosing the first vector of a symplectic basis nonzero and the second with pairing 1. For each \(\beta\) this is exactly the number of ordered bases \(x_1,x_2,x_3\) with the stipulated diagonal.

There are \((Q-2)(Q^2-2Q+2)\) nonzero coefficient triples with sum not equal to 1: subtract \((Q-1)^2-(Q-2)\) from \((Q-1)^3\). We now have the ordered count for all \(\beta\in L^\times\). Each unordered slope set is counted \(4!\) times since any three are a basis. Multiplication by any element of \(L^\times\) preserves the circuit predicate (it rescales the two output components separately), so the proportion of unordered sets containing 1 is \(4/(Q^3-1)\). This gives the third formula.

## The order-64 example and the scope of the result

Over \(\mathbb F_2[z]/(z^6+z+1)\), with base-two coefficient encoding, \(K^\times=\{1,58,59\}\). For \(S=\{1,2,3,4\}\) the unique linear relation over \(K\) has coefficient vector \((1,1,1,0)\), whose \(Q+1\) moment is the nonzero element 18. For \(S=\{1,2,5,10\}\), the vector \((58,59,1,1)\) kills both moments. Thus the first example has residual rank 4 at degrees 21 and 42, and the second rank 3. This identifies the defect behind the [rank separation 325 versus 323](affine_five_direction_joint_subfield_prank_20261210.md#six-directions-refute-the-joint-field-only-rule), not just its location. There are exactly 300 normalized bad slope sets at this pair of blocks: 100 of span 2 and 200 of span 3. This does not imply those are the only blocks that can differ over the whole order-64 census.

[Exact cubic-block replay](../../04-computation/experiments/six_direction_cubic_span_20261210.js) enumerates all normalized slope sets in orders 8 and 64, compares the three counts separately, and records both witness moments. The count of full-span circuits uses the bilinear moment, not a pairwise cross-ratio or affine-span condition alone. The peer problem of how much order a visible affine phase needs to lift is distinct: the present span test explains a residue-field rank defect only.

**Next test:** for three binary digit positions not equally spaced in a cubic subfield, compare the six evaluations with graphs of quadratic maps in the smallest field containing the commuting Frobenius operators. The proof above needs a single three-cycle of conjugates to turn all pair columns into one moment.
