# Prime-order toric descent: exact unit-label census and a nonlifting matcher

In the [unramified polarized toric Kummer model](fermat_nonsplit_toric_unramified_recovery_horizon_20261210.md), let \(p\) be odd, let \(Q\) be the residue cardinality prime to \(p\), and let the torus descent action \(G\) have order \(p\). Write \(T=\mathbf Z_p\) for the trivial lattice, \(P=\mathbf Z_p[C_p]\) for the regular lattice, and \(I\) for the augmentation ideal, isomorphic to \(\mathbf Z_p[\zeta_p]\) with generator acting by multiplication by \(\zeta_p\). All tensor and symmetric powers below are over \(\mathbf Z_p\) with diagonal action.

**Census.** Every torus lattice \(L\) has the form \(T^u\oplus I^v\oplus P^w\). Set \(g=\operatorname{rank}L\) and
\[
 A=\binom{u+1}{2}+\binom v2,\qquad B=uv,\qquad
 C=\frac{\binom{g+1}{2}-A-(p-1)B}{p}.
\]
If \(p\nmid Q-1\), the raw unit-label group is zero. If \(b=v_p(Q-1)\ge1\), the raw group is
\[
 \mathcal U\simeq(\mathbf Z/p^b)^A\oplus(\mathbf Z/p)^B\oplus(\mathbf Z/p^{b+1})^C.
\]
The weighted Smith descent operator \(Y\mapsto G^{-1}YG^{-T}-Y\) has exactly \(2uv\) nonunit, nonzero Smith factors, all of valuation one. The count of high-order labels and the count of lost *linear* digits therefore come from different blocks. Neither count is a count of polarized isomorphism types.

## 1. The lattice and tensor calculations

For the standard three-block classification (compare [Reiner on integral representations](https://msp.org/pjm/1978/78-2/pjm-v78-n2-p16-s.pdf)), take the kernel of the cyclic norm on \(L\). It is saturated and free over the cyclotomic DVR, so is \(I^v\); the quotient is free with trivial action. For quotient lifts \(t_j\), the vectors \((G-1)t_j\) define the extension matrix in
\[
 I^v/(G-1)I^v\simeq \mathbf F_p^v.
\]
Changing the lifts removes arbitrary \((G-1)I^v\)-multiples independently. Changes of bases in the kernel over the DVR and in the quotient over \(\mathbf Z_p\) realize all row and column operations over \(\mathbf F_p\). Its rank normal form splits into rank-one trivial/cyclotomic extensions and unpaired summands. The nonzero extension \(0\to I\to P\to T\to0\) has \((G-1)\cdot1\) generating \(I\) over the DVR, hence supplies each paired summand. This proves the decomposition.

If \(M\) is any lattice, \(P\otimes M\) with diagonal action is regular-free of rank \(\operatorname{rank}_{\mathbf Z_p}M\), by untwisting \(h\otimes m\mapsto h\otimes h^{-1}m\). The unordered-pair basis of \(\operatorname{Sym}^2 P\), including repeats, has all orbits of length \(p\), because \(p\) is odd; it is free of rank \((p+1)/2\) over the group ring. The augmentation derivation
\[
 \operatorname{Sym}^2 P\longrightarrow P,\qquad xy\longmapsto \varepsilon(x)y+\varepsilon(y)x
\]
is equivariant, surjective, and has kernel \(\operatorname{Sym}^2 I\): choose any integral section of augmentation and split into the two mixed degrees and the single symmetric square of that section; the factor 2 is a unit. The target is regular-free and the group ring is local, so the kernel is free of rank \((p-1)/2\).

To compute \(I\otimes I\), tensor the augmentation exact sequence with \(I\). The surjection \(P\otimes I\to I\) is a map from a regular-free module of rank \(p-1\) onto the residue-DVR quotient \(P/(\sum G^i)\). At least one free basis element has image a unit in the DVR, because the images generate. Use it to eliminate all other images by group-ring operations. The kernel on that first free coordinate is the norm ideal \(T\), while every remaining coordinate contributes \(P\). Thus \(I\otimes I\simeq T\oplus P^{p-2}\).

It follows that \(\operatorname{Sym}^2 L\) contains exactly \(A\) trivial and \(B\) cyclotomic summands, with the remaining \(C\) regular. Integral symmetric matrices identify with \(\operatorname{Sym}^2 L\) in the present odd characteristic coefficient setting. The label quotient is the cokernel of \(QG-1\) on this module. On \(T,I,P\), evaluation at \(Q^{-1}\) in their cyclic presentations gives cyclic quotients with orders respectively associated to \(Q-1\), \(\Phi_p(Q)\), and \(Q^p-1\). When \(Q\equiv1\bmod p\), their valuations are \(b,1,b+1\); when not, all are zero. For the descent Smith calculation, \(Y\mapsto YN^{-1}\) is an intertwining identification over \(\mathbf Q_p\), but use the integral module of **all** \(Y\), namely \(L\otimes L\) with the inverse action. The only cyclotomic factors in it are \(T\otimes I\) and \(I\otimes T\), with total multiplicity \(2uv\), by the tensor calculation above. Cokernels of \(G-1\) on \(T,P\) are torsion-free, and that on \(I\) has one \(p\)-factor. This proves the claims.

In particular a single pure cyclotomic lattice, even with no permutation basis, has \((p-1)/2\) label factors of order \(p^{b+1}\) and **no** weighted Smith loss. For \(p=3\), \(T\oplus I\) has label factors of orders \(3^b,3,3^{b+1}\) and two linear Smith factors of order three.

## 2. The odd linear loss can occur in an actual finite symplectic matcher

For \(p=3\), fix any \(r\ge3\), take \(v_3(Q-1)=r\), and write \(k=3^{r-1}\), \(R=r+1\). Such residue sizes exist, for example \(Q=2^{2\cdot3^{r-1}}\). Put
\[
 G=1\oplus\begin{pmatrix}0&-1\\1&-1\end{pmatrix},\quad
 H=G^{-T},\qquad
 N=\begin{pmatrix}3&0&0\\0&2&1\\0&1&2\end{pmatrix},\quad
 X=\begin{pmatrix}0&1&0\\1&0&0\\0&0&0\end{pmatrix}.
\]
Here \(GNG^T=N\) and \(a=1\). Let
\[
 A_0=\begin{pmatrix}6&3&6\\5&3&3\\7&6&6\end{pmatrix},\quad
 D_0=\begin{pmatrix}1&0&0\\0&1&1\\0&1&1\end{pmatrix},\quad
 Z=\begin{pmatrix}3&0&-3\\0&-2&-2\\-3&-2&0\end{pmatrix},\qquad X'=X+kZ .
\]
There is a symplectic intertwiner modulo \(3^R\):
\[
 M=\begin{pmatrix}1+kA_0&0\\3kD_0&1-kA_0^T\end{pmatrix}.
\]
Indeed \(k^2=0\bmod 3^R\), the infinitesimal matrix is symplectic since \(D_0\) is symmetric, and the required tests for inertia and Frobenius reduce to
\[
\begin{gathered}
 A_0N+NA_0^T=0\bmod9,\qquad D_0N=ND_0=0\bmod3,\qquad D_0G=HD_0\bmod3,\\
 A_0-GA_0G^{-1}=3XD_0\bmod9,\qquad
 Z=A_0X+X(GA_0G^{-1})^T\bmod9.
\end{gathered}
\]
These identities are direct products of the displayed matrices. The lower-right Frobenius identity follows also by transposing the upper-left identity and using \(D_0G=HD_0\bmod3\). In these first-order equations \(Q=1\bmod9\).

Its torus block cannot be the reduction modulo \(3^r\) of *any* integral centralizer: exact centralizers are block diagonal for the trivial and cyclotomic summands because their rational spectra are disjoint, whereas \(1+kA_0\) has nonzero lower mixed entries modulo \(3^r\). Thus an odd extra digit can be necessary to recover a specified matcher, not merely to apply weighted Smith projection.

**The two labels nevertheless agree integrally.** On the trivial block \(kZ\) is divisible by \(3^r\); on the mixed block it dies in the order-three quotient. On the cyclotomic diagonal block, the primitive invariant linear functional on a symmetric block \(\left(\begin{smallmatrix}x&y\\y&z\end{smallmatrix}\right)\) is \(2x-2y+2z\) and it vanishes on that block of \(Z\). This summand is one regular lattice, on which a primitive invariant functional is a unit times augmentation. Its quotient modulo \(Q-1\) is given by augmentation, so this block of \(Z\) lies in \(3^r\) times the cyclic label group of order \(3^{r+1}\). Multiplication by \(k\) kills it. Hence this example separates **a nonlifting finite comparison** from **nonrecoverability of the arithmetic label**; only the former is proved here. The nonlinear recovery horizon for general mixed odd cyclotomic descent remains open in this analysis.
