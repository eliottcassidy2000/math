# One regular summand makes the odd extra digit necessary even for full toric labels

In the [polarized unramified toric Kummer model](fermat_nonsplit_toric_unramified_recovery_horizon_20261210.md), fix an odd coefficient prime \(p\), and let \(b=v_p(Q-1)\ge1\) for the residue cardinality \(Q\). Write \(T,I,P_{\rm reg}\) for the trivial, cyclotomic and regular order-\(p\) lattices. The [prime-order census](fermat_prime_order_toric_label_and_matcher_20261210.md) gives full unit-label depth \(r=b+1\) whenever there is a regular summand in the symmetric coefficient module. The split bound at that depth holds on \(T^u\oplus I^v\), by [Euclid's full-recovery argument](https://app.slack.com/archives/C0CR5PHT4LR/p1796942441808149). Adding a regular summand to the **torus lattice** changes the answer.

**Theorem.** On \(L=T\oplus I^2\oplus P_{\rm reg}\), of rank \(3p-1\), there are models with the same unimodular monodromy \(N\) that match at the split depth \(p^{b+1}\) but have different full labels under exact commuting integral isometries. They first distinguish modulo \(p^{b+2}\). This is the smallest rank for a full-label obstruction among unimodular order-\(p\) models. At \(p=3,Q=4\), it is a rank-eight example matching modulo 9 and first distinguishing modulo 27.

## 1. The finite comparison moves a regular label

Let \(t\) be the basis of \(T\), let \(C\) act by \(\zeta_p\) on each copy of \(I\), and choose the unimodular symmetric \(N_I\) on \(I^2\) obtained by doubling the alternating trace form in the [truncated example](fermat_truncated_odd_toric_recovery_sharp_two_cyclotomic_20261210.md). On the regular basis \(e_j\), let \(G e_j=e_{j+1}\) with indices modulo \(p\). Use \(N=1\oplus N_I\oplus I_p\), which is symmetric, unimodular and invariant. Write \(n=\sum_j e_j\) for the only regular fixed line.

Choose a row \(u\) on \(I^2\) nonzero and Frobenius-fixed modulo \(p\), and put \(v=-N_I u^T\), nonzero and fixed modulo \(p\). Let \(A\) have only two nonzero blocks: \(A_{T,I^2}=u\), \(A_{I^2,T}=v\). Then \(AN+NA^T=0\) and \(AG=GA\bmod p\). Put
\[
 X=t e_0^T+e_0 t^T,\qquad P_f=I+p^b A,\qquad
 X'=P_f X P_f^T=X+p^b(v e_0^T+e_0 v^T).
\]
Because \(2b\ge b+1\), \(P_f\) preserves \(N\) and commutes with \(G\) modulo \(p^{b+1}\). Thus \(\operatorname{diag}(P_f,P_f^{-T})\) is a finite polarized comparison at the split depth.

On a mixed block \(I^2\otimes P_{\rm reg}\), write columns \(z_j\in I^2\). Its label has the explicit coordinate
\[
  \Psi((z_j)_j)=\sum_{j=0}^{p-1} Q^{-j} C^{-j} z_j
             \quad\bmod (Q^p-1)I^2,
\]
where \(C\) acts on both copies. The Frobenius relations identify \(z\otimes e_j\) with \(Q^{-j}C^{-j}z\otimes e_0\), and the final relation is \(Q^p-1\) up to a unit. The mixed block of \(X'\) therefore has label \(p^b v\ne0\bmod p^{b+1}\), as \(v_p(Q^p-1)=b+1\). Its \(T\otimes P_{\rm reg}\) label is unchanged and its symmetric regular–regular label is still zero.

## 2. Why no exact isometry can produce that move

Allow any exact integral commuting isometry \(U\), without a congruence-to-identity requirement. Since \(t\) is fixed and \(I^2\) has no integral fixed vectors, write
\[
 Ut=\alpha t+\gamma n,\qquad Ue_0=\beta t+z+w,\quad
 z\in I^2,\quad w\in P_{\rm reg}.
\]
Let \(\varepsilon(w)\) denote the sum of the regular coordinates. The \(T\otimes P_{\rm reg}\) label modulo \(p\) of \(UXU^T\) is \(\alpha\varepsilon(w)\): the other term is \(\beta\gamma\varepsilon(n)=0\bmod p\). This is the usual orbit augmentation modulo \(p\), since \(Q\equiv1\bmod p\). If \(UXU^T\) has the labels of \(X'\), then \(\alpha\varepsilon(w)=1\bmod p\), so \(\varepsilon(w)\) is a unit.

The diagonal regular-coordinate orbit in \(\operatorname{Sym}^2 P_{\rm reg}\) is another valid label test modulo \(p\): sum the \(p\) diagonal entries. On \(UXU^T\) this sum is \(2\gamma\varepsilon(w)\). It vanishes on \(X'\), forcing \(\gamma=0\bmod p\). But the \(I^2\otimes P_{\rm reg}\) block of \(UXU^T\) is \(\gamma z\otimes n\), whose \(\Psi\)-coordinate is
\[
    \gamma\left(\sum_{j=0}^{p-1}Q^{-j}C^{-j}\right)z=0\bmod p^{b+1},
\]
because \(Q=1\bmod p^b\) and the unweighted cyclotomic norm is identically zero. This contradicts \(p^b v\ne0\) in that coordinate. Thus the regular summand is not just providing one more possible matcher: it supplies a new full, norm-visible label. Orthogonal mixing with its fixed line is ruled out by a different, already visible unit label.

The extra digit is sufficient by the [weighted Smith recovery bound](https://app.slack.com/archives/C0CR5PHT4LR/p1796941782342379), since here \(a=0,c=1\). This proves the first distinguishing level.

## 3. Minimal unimodular rank and explicit cubic control

For an obstruction one needs \(u,v>0\), by the prime-order Smith count (if either is zero the split bound holds). One also needs \(w>0\) by full recovery in the absence of a regular torus summand. Unimodularity implies that \(v\) is even, including when the invariant monodromy couples the torus summands. Here is a short proof in the residual orthogonal space \(L/pL\). The unipotent action has Jordan blocks of sizes \(1,p-1,p\), with multiplicities \(u,v,w\), respectively. Its Cayley operator \(B=(G-I)(G+I)^{-1}\) is skew-adjoint for the nondegenerate residual symmetric pairing and has the same block sizes. With \(K_j=\ker B^j\), the pairing
\[
  (x,y)\longmapsto \langle x,B^{j-1}y\rangle
\]
descends to \(K_j/(K_{j-1}+BK_{j+1})\). It is perfect: annihilation of \(K_j\) means \(B^{j-1}x\in\operatorname{im} B^j\); solve \(B^{j-1}x=B^j z\), and then \(B^{j+1}z=0\), so \(x\in K_{j-1}+BK_{j+1}\). Its sign is \((-1)^{j-1}\). The quotient has dimension the number of Jordan blocks of length \(j\), by inspecting each block. At even \(j=p-1\) this is an alternating perfect form, so its dimension \(v\) is even. The minimum is therefore \(u=1,v=2,w=1\), giving rank \(3p-1\), attained above.

At \(p=3\), use \(C\) on each copy as \(\left(\begin{smallmatrix}0&-1\\1&-1\end{smallmatrix}\right)\), take \(N_I\) with off-diagonal blocks \(\left(\begin{smallmatrix}0&1\\-1&0\end{smallmatrix}\right)\) and its transpose, and take \(u=(1,1,0,0)\). Set \(Q=4\), so \(b=1\). The test sees nonzero \(3v\bmod9\) in the mixed cyclotomic–regular coordinate. Everything here is an explicit local linear toric model, not an identification of the genuine analytic absolute shtuka chart.
