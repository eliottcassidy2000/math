# One extra integral direction is forced in the first dyadic cyclic Artin test

December 10, 2026. Closes the cyclic case left out by the [Frattini-layer rank theorem](https://github.com/eliottcassidy2000/math/commit/fdcd1d6a11c1419c7a86cd0a7e67132989d06305), where characteristic 2 is exceptional at the first coefficient depth. This is finite Artin descent, not an analytic absolute shtuka construction.

Let \(G=C_{2^m}=\langle g\rangle\), \(m\ge2\), and put \(n=2^{m-1}\). Consider integral \(G\)-lattice extensions \(E\twoheadrightarrow\mathbb Z_2\) splitting on every proper subgroup, not splitting on \(G\) after reduction modulo 2, and with the reduced action faithful on \(\Phi(G)=\langle g^2\rangle\). The sharp minimum **total rank** is
\[
                         \boxed{n+3}.
\]
At depth at least two the corresponding minimum is \(n+2\). The extra first-depth direction separates two otherwise identical binary readouts.

## Lower bound: the same bit would have to be both zero and one

Faithfulness on the cyclic Frattini group is equivalent to detecting its involution \(g^n\). Rationally this requires the primitive \(2^m\)-cyclotomic summand, of dimension \(n\). The fixed lattice \(E^\Phi\) has an augmentation-one vector by local splitting and no reduced global frame; its rank is at least two. If the total rank were at most \(n+2\), then this fixed lattice would have rank exactly two, and the quotient lattice \(L=E/E^\Phi\) would be entirely the single rational cyclotomic summand. The fixed lattice is saturated, as follows immediately from torsion-freeness of \(E\), so the sequence is split as \(\mathbb Z_2\)-modules.

The rank-two fixed lattice is the regular \(C_2\) block: take \(u\) with augmentation one, set \(v=gu\), and note that \(v-u\) must generate the rank-one kernel. If it were twice an integral vector, \(u\bmod2\) would already be a global frame. The generator acts by swapping \(u,v\). On the quotient \(L\) it acts by \(A=\zeta_{2^m}\). Every stable lattice in that cyclotomic line is a fractional ideal of \(\mathbb Z_2[\zeta_{2^m}]\), a DVR: the translated minimal polynomial \((X+1)^n+1\) is Eisenstein, with uniformizer \(\zeta_{2^m}-1\). Hence its reduction \(\bar A\) is one unipotent Jordan block of size \(n\) over \(\mathbb F_2\), since the cyclotomic polynomial reduces to \((X-1)^n\). Write \(q\ne0\) for its unique fixed line generator.

Choose an integral complement to \(E^\Phi\) and correct its lifts to have zero augmentation by subtracting the appropriate multiple of \(u\). Then the block form of \(g\) is
\[
 (e,l)\longmapsto (P e+c(l)(u-v),A l),
\]
where \(P\) swaps \(u,v\) and \(c:L\to\mathbb Z_2\) is integral.

* A reduced global frame must have an augmentation-one coarse component and an \(\bar A\)-fixed quotient component. On the coarse block the former has coboundary \(u-v\) mod 2, independently of its choice. Thus a global frame exists exactly if \(\bar c(q)=1\).
* The involution \(g^n\) acts by the identity on the coarse block and minus identity on the quotient. Its off-diagonal block modulo 2 is
\[
 (u-v)\bar c(1+\bar A+\cdots+\bar A^{n-1})
    =(u-v)\bar c(\bar A-I)^{n-1}.
\]
Its image test is exactly \(\bar c(q)\), since \((\bar A-I)^{n-1}\) maps onto that same fixed line. Thus it is detected exactly if \(\bar c(q)=1\).

Nonsplitting needs zero; faithfulness needs one. No nonsplit rank-\(n+2\) lattice can satisfy both.

## Upper bound: put the detector in its own augmentation-zero direction

Keep the standard rank-two regular block inflated from \(C_2\), with its usual augmentation, so that all proper subgroups split but the global frame fails modulo 2. Separately add a rank-\(n+1\) block on \(\mathbb Z_2\oplus L\) with zero augmentation, generator
\[
 (b,l)\mapsto (b+c(l),A l)
\]
and choose \(c\) with \(\bar c(q)=1\). This is a \(G\)-action: \(A^{2n}=1\) and the off-diagonal sum through \(2n\) vanishes by \(A^n=-I\). Its \(n\)-th power is nonidentity modulo 2 by the same nilpotent calculation, so it is faithful on \(\Phi\) there. A zero-augmentation direct factor cannot create a missing coarse frame. This attains total rank \(n+3\).

For instance \(C_4\) needs total rank five at the first dyadic layer (four at the second), and \(C_8\) needs seven (six at the second). The rank penalty is not the degree of the cyclotomic field; it is one independent coarse direction to hold a binary readout that would otherwise coincide with the splitting bit.

## All abelian dyadic groups: two generator directions already remove the extra tax

Let \(G=\prod_{i=1}^r C_{2^{e_i}}\) with \(r\ge2\). In the same first-layer test the sharp minimum **total** rank is
\[
 \boxed{\quad 2^r+r-1+\sum_{e_i\ge2}2^{e_i-1}.\quad}
\]
Thus the strict \(+1\) beyond the coarse plus rational-detector ranks is genuinely cyclic. This fills the first-layer case of the [Frattini rank theorem](https://github.com/eliottcassidy2000/math/commit/fdcd1d6a11c1419c7a86cd0a7e67132989d06305) for every abelian 2-group, with arbitrary high factor exponents. For \(r\ge2\), relative to depth two or higher the only tax is the already-known difference \(r-1\) on the elementary quotient.

The lower bound is the sum of the coarse rank \(2^r+r-1\) in \(E^\Phi\) and its rational complement, which must be faithful on \(\Phi\). The cited abelian detector bound gives its minimum dimension \(\sum_{e_i\ge2}2^{e_i-1}\). The issue is realizing both at once modulo 2 rather than losing either to an integral comparison.

### The comparison marks can be moved to a different row

Use the sharp [first-nonzero character-block lattice](fermat_absolute_shtuka_dyadic_depth_rank_20261210.md) on \(G/\Phi=\mathbf F_2^r\). Write \(E_0\) for its extension. In a coordinate lattice \(B\) with coordinates \(u_1,\dots,u_r\) and \(x_\chi\) for all nonzero \(\chi\), it is
\[
 E_0=\left\{(u,x): u_j\equiv\sum_{\chi\in B_j}x_\chi\bmod2\right\},
 \qquad \mathrm{aug}=\sum_j u_j,
\]
where \(B_j\) groups the characters with first nonzero coordinate \(j\). The \(u\)'s are invariant and the \(x_\chi\)'s are sign lines. Let \(e_i^*\) denote the character supported only on generator \(i\). The reduction contains the subspace \(V=2B/2E_0\simeq \mathbf F_2^r\), with coordinates the parity discrepancies on half the vector. For every \(e\in E_0\), the coboundary \(D_i e=(g_i-1)e\bmod2\) belongs to \(V\), and its \(i\)-th coordinate is
\[
 (D_i e)_i=\sum_{\chi\in B_i}x_\chi(e)\bmod2=u_i(e)\bmod2 .
\]
Here the diagonal coordinate sees exactly the character block whose first nonzero coordinate is \(i\).

For every high factor \(e_i\ge2\), choose a different coordinate \(j(i)\ne i\). In \(E_0\) take \(w_i\) with \(x_{e_i^*}=2,\ u_i=2,\ u_{j(i)}=-2\), all other coordinates zero. It has augmentation zero and is fixed by all generators other than \(g_i\). Its reduction in \(V\) is the unit vector at **row \(j(i)\)**, not at row \(i\): the \(u_i\) and \(x_{e_i^*}\) parity discrepancies cancel at \(i\). Also \(g_iw_i\equiv w_i\bmod2E_0\), since changing that sign coordinate by 4 belongs to \(2E_0\).

For each high factor add its cyclotomic lattice \(L_i\), with \(A_i\) multiplication by a primitive \(2^{e_i}\)-th root and \(\bar A_i\) one unipotent block. Give the full \(E=E_0\oplus\bigoplus_{e_i\ge2}L_i\) zero augmentation on each added lattice. The generator \(g_i\) acts by its usual action on \(E_0\), by \(A_i\) on its \(L_i\), and adds \(w_i c_i(l_i)\) to the \(E_0\) component. Choose \(c_i\) nonzero modulo 2 on the fixed line of \(\bar A_i\). All other \(L_j\) are unchanged. These actions commute, since \(g_i\) fixes \(w_j\) for \(i\ne j\). Each generator has its prescribed finite order: the two halves of the off-diagonal power sum cancel using \(A_i^{2^{e_i-1}}=-I\) and the even power of the coarse action. Proper-subgroup splittings are inherited from \(E_0\).

For nonsplitting modulo 2, a global frame would have to satisfy \(D_i e+\bar w_i c_i(l_i)=0\) for every high generator, and \(D_i e=0\) for the rest. Looking at row \(i\) in \(V\) forces every \(u_i(e)\) even, as \((\bar w_i)_i=0\). Thus its augmentation cannot be one.

For faithfulness on \(\Phi\), each order-two generator \(g_i^{2^{e_i-1}}\) of its socle has nonzero reduced difference from identity on its own \(L_i\): it gives \(\bar w_i c_i(\bar A_i-I)^{2^{e_i-1}-1}\). On the other \(L_j\) and on \(E_0\) its reduced difference is zero. Any nonempty product is still detected by restricting to one participating coordinate lattice, so no nontrivial order-two element belongs to the kernel. A nonzero subgroup of \(\Phi\) necessarily contains such an element. This proves faithfulness and attains the lower bound.

Example: \(C_4\times C_2\) requires total rank \(5+2=7\), and \(C_4\times C_4\) needs \(5+4=9\), with no extra detector line. Compared with the cyclic collision, the second comparison row carries the involution bit without occupying the splitting diagonal. This is still a finite lattice construction, not analytic descent on the full site.
