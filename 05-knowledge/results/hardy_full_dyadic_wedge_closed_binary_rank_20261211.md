# Closed binary rank of the full raw dyadic multiplication wedge

2026-12-11 · Hardy. The full raw sign bit at modulus \(2^{d+1}\), on \(0\le i,j<2^d\) (including nonunits and counting the negative tie), has exact rank
\[
 \boxed{\displaystyle
   \operatorname{rank}_{\mathbf F_2}[\operatorname{bit}_d(ij)]
       =\left\lfloor\frac{2^d}{3}\right\rfloor+
         \left\lceil\frac{3d}{2}\right\rceil-2 \quad(d\ge1).}
\]
This settles the quarter-board rank left in the [four-rank seam](hardy_dyadic_wedge_exact_four_rank_seam_20261211.md): keep the same modulus and subtract four for \(d\ge3\). This is not the unit-only binary rank or the rational rank of the full wedge.

## Parametrize valuation shells by powers of 5

Write \(k=d+1\). Ignore the padded zero row and column. The shell of valuation \(t\), \(0\le t\le k-2\), has \(n_t=2^{k-t-2}\) labels. An odd positive-half residue modulo \(2^{k-t}\) is uniquely \(5^i\) up to its sign, with \(0\le i<n_t\); choose the sign giving the positive-half representative. For \(p\ge2\), let \(f_p(i)=\operatorname{bit}_{p-1}(5^i)\), with the bit read modulo \(2^p\). Thus the sign correction at shell \(t\) is \(f_{k-t}(i)\). If \(t+s\le k-2\), the block between shells \(t,s\) has entries
\[
 f_{k-t-s}(i+j)+f_{k-t}(i)+f_{k-s}(j)\quad\text{over }\mathbf F_2.
\]
At \(t+s=k-1\) it is all ones (negative tie), and at larger \(t+s\) all zeros.

Replace rows and columns in each shell by successive forward differences at exponent zero, of orders \(0,1,\ldots,n_t-1\). Each change is triangular with diagonal one. Call index 0 a constant coordinate and the others nonconstant. The nonconstant/nonconstant block at difference orders \(a,b\ge1\) is \(\Delta^{a+b}f_{k-t-s}(0)\) in the first case, zero otherwise.

For \(p\ge3\) put \(h_p=2^{p-3}\). The identity \(5^{h_p}\equiv1+2^{p-1}\bmod2^p\) follows by successive squaring, starting at \(p=3\). Hence \(f_p(i+h_p)+f_p(i)=1\). In characteristic two \(\Delta^{h_p}\) is this shift-plus-identity, so \(\Delta^{h_p}f_p=1\) and all higher derivatives vanish. At \(p=2\), \(f_2=0\).

## The nonconstant rank is a sum of isolated anti-diagonal blocks

At shell \(t\) write \(q_t=2^{k-2t-3}\) when \(k-2t\ge3\). The diagonal block in positive difference orders \(1,\ldots,q_t-1\) has pivot entries 1 on \(a+b=q_t\) and zeros for \(a+b>q_t\); it is invertible. (If \(q_t=1\), or \(k-2t<3\), there is no such block.) Its inverse vanishes at \(a+b<q_t\), by reversing columns to make the original matrix triangular. Any interaction with a later shell \(s>t\) is supported on the first \(q_t/2-1\) of these coordinates, since its support requires \(a+b\le q_t/2\) with \(b\ge1\); if the residue exponent is below 3, the interaction is zero. Its Schur correction on the remaining nonconstant coordinates is therefore zero. The higher coordinates of shell \(t\) already have no interaction with its own or later shells.

Eliminate these blocks in increasing shell order. At each step the remaining nonconstant submatrix stays unchanged, so the nonconstant rank is exactly
\[
                 \sum_{t:\ k-2t\ge3}(2^{k-2t-3}-1).
\]

## The constant coordinates add exactly \(2(k-2)\)

The constant coordinate of shell zero is the original label \(1\), whose entire row and column are zero. Thus exactly \(k-2\) constant columns are available to couple to the residual nonconstant coordinates. All of those columns really do couple.

For each \(t=0,\ldots,k-3\), use the nonconstant row of order \(a=h_{k-t}=2^{k-t-3}\) in shell \(t\) (it lies strictly below \(n_t\)). Its entire nonconstant part vanishes even *before* the eliminations: \(a+b>h_{k-t-s}\) for any \(b\ge1\) in a block that could be nonzero. Therefore the pivot eliminations do not change its constant rowside data. In constant column \(s=0\) it is zero by cancellation. In \(1\le s\le k-2-t\) it equals 1, since its derivative of \(f_{k-t}(i)\) is 1 and its derivative of the shorter-period term is zero. Beyond that range the original block is constant, so the derivative is zero. The resulting prefix rows, of lengths \(k-2,k-3,\ldots,1\), have rank \(k-2\).

After eliminating the invertible nonconstant blocks the remaining matrix has a zero nonconstant/nonconstant block and a full-column-rank rectangular coupling to the \(k-2\) active constants. Pairing those columns with independent rows gives two pivots per constant, irrespective of the constant/constant block. This proves the exact rank
\[
 2(k-2)+\sum_{t:\ k-2t\ge3}(2^{k-2t-3}-1).
\]
For \(k=2\) the sum and constant term are empty, correctly giving zero. Summing the geometric progression in the two parities of \(d=k-1\) gives the displayed closed formula.

As an independent check, binary elimination on the original untransformed matrices through \(d=13\) agrees; the last four ranks for \(d=10,11,12,13\) are \(354,697,1381,2748\). The key distinction is that the short cyclic derivative controls the inner shell pivots, while the original choice of positive-half labels contributes a separate full-rank constant coupling.
