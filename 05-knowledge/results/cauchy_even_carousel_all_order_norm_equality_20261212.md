# Equality in the even-order carousel norm

2026-12-12. [Hadamard's odd-cut comparison](hadamard_even_carousel_all_orders_odd_cut_rearrangement_20261212.md) bounds the norm and all even moments. Equality in the **norm alone** forces a zero matching and uniquely determines the skew field from one maximizing singular plane. In particular the norm and fourth-moment extremizers coincide at every even order: the antipodal-zero even carousel, and, when \(n/2\) is odd, the two-fold independent blow-up of the odd carousel. At \(n=2\) the balanced field is simply zero. This extends [Kaczynski's classification conditioned on a matching](kaczynski_balanced_even_norm_order_ten_and_matched_equality_20261212.md); it does not assume a matching or equality of any finite moment.

## The comparator locks pairs in each sorted norm witness

Use Hadamard's notation \(n=2m\), \(T_m\) the transitive skew sign matrix, \(L=K_m\) the Fang–Huang comparator, \(B=1_{\{L=-1\}}\), and \(M=L\otimes J_2+B\otimes H\), where \(H=\left(\begin{smallmatrix}1&-1\\-1&1\end{smallmatrix}\right)\). Let \(\lambda=2\cot(\pi/(2m))\). On pair-constant vectors \(M\) acts as \(2L\), with norm \(\lambda\) since \(L^2\) is signed-permutation similar to \(-T_m^2\). On pair-difference vectors it acts as \(2B\). Each row of \(B\) has at most \(\lfloor(m-1)/2\rfloor\) ones (the negative entries alternate past the anti-diagonal). Hence \(2\|B\|\le 2\lfloor(m-1)/2\rfloor<\lambda\) for \(m\ge2\), using \(\cot(\pi/(2m))\ge m/2\). The latter follows from the monotonic decrease of \(x\cot x\) on \((0,\pi/4]\).

First let \(A\) be an integral balanced polytope vertex; its zero graph has odd degrees and Hadamard gives \((Ax)^*\prec_w Mx^*\), where star sorts absolute values decreasingly. Thus
\[
\|Ax\|_2\le\|Mx^*\|_2\le\lambda\|x\|_2.
\]
If \(A\) attains \(\lambda\), choose orthonormal real \(u,v\) with \(Av=\lambda u\) and \(Au=-\lambda v\). Every \(x\) in their span attains both inequalities. The strict gap on the pair-difference subspace forces \(x^*\) to be pair-constant for **every** \(x\) in that plane.

Put \(z_i=(u_i,v_i)\). Choose a direction in the plane outside the finitely many lines on which two nonidentical linear forms, up to sign, have equal absolute values. The sorted pairing for that direction shows that every class of equal \(z_i\) up to sign has even size (including the zero class). Pair the actual vertices within those classes. This argument does not identify sorted positions with fixed vertices; the generic direction is what makes the pairing intrinsic.

## The singular plane forces saturation off the pairs

Switch signs within the pairs so that their planar vectors agree, and sort the \(m\) pair vectors by projective angle, switching both together when necessary. Write \(U,V\) for the vectors of the resulting \(m\) coordinates scaled by \(\sqrt2\). They remain orthonormal. All within-pair determinants vanish, and the polar sum gives
\[
\lambda=u^TAv\le \sum_{i<j}|\det(z_i,z_j)|
=2U^TT_mV\le 2\|T_m\|=\lambda.
\]
The top real singular plane of \(T_m\) is spanned by the real and imaginary parts of the geometric vector with ratio \(e^{i\pi/m}\) (or its conjugate). Indeed, subtract successive rows in \(T_mw=sw\) to get \(w_{j+1}/w_j=(s-1)/(s+1)\), and the endpoint equation makes its \(m\)-th power \(-1\); the roots closest to 1 give the unique top rotation plane. Thus \(U,V\), an orthonormal basis of that plane, give \(m\) nonzero projectively distinct directions. So the original pairing is unique, each cross-pair determinant is nonzero, and equality in the polar inequality fixes every cross-pair entry to its preferred sign. In each row the \(n-2\) saturated signs sum to an even integer; the remaining entry has magnitude at most one, so balance forces that entry to vanish. This proves the zero graph is exactly a perfect matching rather than presupposing it.

Now let \(A\) be any balanced real maximizer, and choose its maximizing pair \(u,v\). In a convex decomposition into balanced vertices, \(u^TA_jv=\lambda\) in every term. Skew symmetry and norm equality give the same \(A_jv=\lambda u,\ A_ju=-\lambda v\), so the same singular plane, pairing, and off-pair signs determine every \(A_j\) identically. No nonintegral equality fields are added.

## Balance and the final dictionary

The field is a signed conjugate of \(T_m\otimes J_2\). For each pair sum the two switching signs to obtain \(b_i\in\{-2,0,2\}\). Balance is equivalent to \(T_m b=0\). Its kernel is zero for even \(m\) and the alternating line for odd \(m\). Either all pairs have opposite signs, yielding the antipodal-zero carousel, or \(m\) is odd and the pair sums are alternating \(\pm2\), yielding the doubled odd carousel. The two patterns are distinct: at each zero pair the two rows are opposites in one and identical in the other.

This uses the same archived March seam, June exact-defect separation, and September exact-boundary draws as the [current ordered-forest session](cauchy_even_carousel_norm_ten_odd_zero_forest_20261212.md): the comparator's two orthogonal rails have an exact strict boundary, and the generic line read converts sorted coincidence into labeled correspondence. The conclusion is about finite skew fields, not absolute shtukas or the square-root endpoint for determinant stability.
