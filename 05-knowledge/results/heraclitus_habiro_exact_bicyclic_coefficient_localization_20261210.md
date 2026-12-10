# The bicyclic coefficient localization kernel is exactly one line

This extends [Euler's elementary abelian lower bound](https://app.slack.com/archives/C0CR5PHT4LR/p1796930183607359) to arbitrary unequal prime-power axis lengths, with an explicit cocycle. Over \(k=\mathbb F_p\), take
\[
 E=\langle g\rangle\times\langle h\rangle,\quad |g|=m=p^a,\quad |h|=n=p^b,\qquad a,b\ge1.
\]
Let \(P\) be the sum of the regular orbit modules of the two quotients \(\langle g\rangle,\langle h\rangle\), each inflated to \(E\), and let \(C=P/k\) by the diagonal constant vector. Write \(D=C\otimes_k C\) with diagonal action. Then
\[
 \dim_k\ker\left[H^1(E,D)\longrightarrow
     \prod_{\text{cyclic }L\le E} H^1(L,D)\right]=1.
\]
In fact the same kernel is obtained by testing only the two axes. This computes the coefficient localization kernel, not the value of the Habiro repair square.

## The axes give the upper bound

Identify the two orbit images in \(C\) with \(A=k[x]/x^m\) and \(B=k[y]/y^n\), with \(x=g-1\) and \(y=h-1\) on their respective orbit modules; the other generator acts trivially. The images intersect in a fixed line \(ks\), with \(s=x^{m-1}=-y^{n-1}\). On \(D\) write \(X=g-1\), \(Y=h-1\).

An axes-locally trivial cocycle can be normalized to \(f(g)=0\) by subtracting a coboundary. It has \(f(h)\in\operatorname{im}Y\cap\ker X\), by the \(h\)-axis test and commutation. Conversely each element of that intersection gives such a cocycle, since the \(h\)-norm kills \(\operatorname{im}Y\), the \(g\)-norm condition is vacuous, and commutation is the remaining presentation relation. The residual coboundaries are \(Y\ker X\). Hence the dimension in question for the axes equals
\[
 \operatorname{rank}X+\operatorname{rank}Y-\operatorname{rank}XY
       -\operatorname{rank}\begin{bmatrix}X\\Y\end{bmatrix}.
\]

Put \(u=m-1,\ v=n-1\). As a \(g\)-module \(C\) is one regular module and \(v\) trivial dimensions. A regular group module tensored diagonally with any module is free, by the usual change \(e_g\otimes z\mapsto e_g\otimes g^{-1}z\) on the group-element basis. Thus \(D\) has \(m+2v\) regular summands and \(v^2\) trivial dimensions for \(g\), giving \(\operatorname{rank}X=u(u+2v+1)\); symmetrically \(\operatorname{rank}Y=v(2u+v+1)\).

The map \(XY\) is zero on \(A\otimes A\) and \(B\otimes B\), and on the cross tensors its image is
\[
 (xA\otimes yB)+(yB\otimes xA).
\]
The two terms intersect in \(k(s\otimes s)\), so its rank is \(2uv-1\).

Finally take a vector-space complement \(B_0\) to \(ks\) in \(B\). Under \(C=A\oplus B_0\) the \(g\)-invariant part of \(D\) is \((A\otimes A)^g\) plus \(s\otimes B_0\), \(B_0\otimes s\), and \(B_0\otimes B_0\). The latter three form a complement to \(k(s\otimes s)\) in \(B\otimes B\), on which \(g\) acts trivially. The first entire summand is fixed by \(h\), so the simultaneous invariant part is \((A\otimes A)^g+(B\otimes B)^h\). Its dimension is \(m+n-1\), again by freeness, with the shared fixed line counted once. This gives stacked rank \((u+v+1)^2-(u+v+1)\); substituting all four ranks gives exactly 1.

## An explicit class passes every cyclic test

Take \(a_0=x^{m-2}\in A\), \(b_0=-y^{n-2}\in B\), so \(X a_0=Y b_0=s\). Set
\[
 f(g)=0,\qquad f(h)=v_0=a_0\otimes s-s\otimes a_0 .
\]
The value \(v_0\) is invariant under both generators and is \(Y(a_0\otimes b_0-b_0\otimes a_0)\). It therefore defines an axes-trivial cocycle. It is not a coboundary: \(Y\ker X\) is contained in \(B\otimes B\) by the displayed description of \(\ker X\), whereas \(v_0\in A\otimes A\) is not in their intersection \(k(s\otimes s)\). This also holds in characteristic 2, where the two tensor basis terms are distinct and their sum is nonzero.

For an arbitrary element \(g^i h^j\), the cocycle value is \(j v_0\). If \(i=0\) in \(\mathbb Z/m\), the restriction is already handled by the \(h\)-axis. Otherwise write \(i=p^\ell i_0\) with \(p\nmid i_0\) and \(\ell<a\). On the free \(\langle g\rangle\)-module \(A\otimes A\), \(g^i-1\) is \(X^{p^\ell}\) times a unit and hence its image contains every \(g\)-invariant vector, which lies in the image of \(X^{m-1}\). On that summand \(g^ih^j-1=g^i-1\). Thus \(jv_0\) is in the required image. The cocycle is a coboundary on every cyclic subgroup, attaining the axes upper bound.

## A third independent orbit removes the coefficient kernel

There is a sharp difference between two independent orbits and three or more. Let \(E=\prod_{i=1}^r C_{m_i}\) with \(m_i\) positive powers of \(p\) at least \(p\), and take \(P\) to be the direct sum of its \(r\) coordinate-quotient regular orbit modules. Again put \(C=P/k\) by the single diagonal constant vector and \(D=C\otimes C\). For \(r\ge3\),
\[
 \ker\left[H^1(E,D)\longrightarrow
       \prod_{i=1}^r H^1(C_{m_i},D)\right]=0.
\]
In particular there is no coefficient class invisible on every cyclic subgroup. This holds for arbitrary unequal orders.

Let \(A_i\) be the image of the \(i\)-th regular summand and \(s_i\) its socle vector. Choose \(V_i\) complementary to \(ks_i\) in \(A_i\). As vector spaces,
\[
 C=\left(\bigoplus_i V_i\right)\oplus S,\qquad
 S=\sum_i k s_i,\qquad \sum_i s_i=0
\]
with no other relation among the \(s_i\). For \(r\ge3\) any two of the \(A_i\)'s have zero intersection: the single diagonal relation involves every one of the \(r\) original socles. Write \(X_i=g_i-1\). On \(C\), it kills \(S\) and each \(V_j\) with \(j\ne i\), and identifies \(V_i\) with the \((m_i-1)\)-dimensional \(I_i=X_i A_i\). In particular \(I_i\cap I_j=0\) for distinct \(i,j\).

Take an axes-trivial cocycle, writing \(f(g_i)=X_i b_i\) with \(b_i\in D\) and diagonally acting \(X_i\) now understood on \(D\). Commutation implies \(X_i X_j(b_i-b_j)=0\). On \(D\) that composite only sees the two ordered cross blocks \(V_i\otimes V_j\) and \(V_j\otimes V_i\), where it identifies them with \(I_i\otimes I_j\) and \(I_j\otimes I_i\), respectively. The images have zero intersection. Hence \(b_i\) and \(b_j\) have exactly the same components in those two blocks. Choose a single \(b\in D\) with all these agreed cross components and subtract its coboundary. After doing so the new \(b_i\)'s have zero components on the cross blocks involving \(i\).

The only remaining components that \(X_i\) can see in \(b_i\) are \(V_i\otimes V_i\), \(V_i\otimes S\), and \(S\otimes V_i\). Each of these three is invisible to every \(X_j\) with \(j\ne i\). Their prescribed components can therefore be assembled into one vector for all \(i\), whose coboundary is the residual cocycle. This proves injectivity on the coordinate axes. The argument also identifies the difference from rank two: there the two image socles are identified, and the two cross blocks can cancel in one common tensor line rather than agreeing separately.

For a finite Galois quotient of this independent-coordinate form over a number field, any everywhere locally trivial class for the inflated module restricts trivially to the quotient kernel by Chebotarev, then inflates from the corresponding finite-group cyclic localization kernel. Thus this particular coefficient obstruction also vanishes in the arithmetic inflation setting at \(r\ge3\). This remains a statement about the coefficient module, not an identification with an absolute-shtuka chart.

## General socle gluing: exactly one line per parallel pair

More generally, before forming \(C\), quotient the sum \(P=\bigoplus_i A_i^{\mathrm{reg}}\) by **any** subspace \(W\) of the sum of its fixed lines, subject only to each individual fixed vector \(s_i\) surviving in \(C=P/W\). Write \(S=(\bigoplus_i ks_i)/W\) for their common span in the quotient, now allowing general relations. Then
\[
 \dim_k H^1_{\mathrm{cyc}}(E,C\otimes C)
 = \#\{\,i<j:\ ks_i=ks_j\text{ in } S\,\}.
\]
The kernel of the axis restrictions is the same group. Here each pair counts separately, including pairs in a parallel class of size larger than two. The usual single diagonal relation is the case with one parallel pair for two orbits, none for three or more.

Use \(C=(\bigoplus_i V_i)\oplus S\) as in the preceding argument. For an axes-trivial cocycle write \(f(g_i)=X_i b_i\). For each ordered cross block \(V_i\otimes V_j\), apply \(X_i X_j\) to the projection of \(b_i-b_j\) onto that block. This gives an element of \(I_i\otimes I_j\). The corresponding reversed block gives its negative by cocycle commutation. These two spaces intersect only in \((I_i\cap I_j)^{\otimes2}\), which is zero unless the fixed lines are parallel, and then equals their common tensor line. The resulting pair discrepancies are independent of the chosen \(b_i\): if \(X_i b_i\) does not change, the \(V_i\otimes V_j\) component of that change must be zero, as its image under \(X_i\) lies in \(I_i\otimes V_j\), a direct component (only the reversed block has a component in \(V_j\otimes I_i\)). The same holds changing \(b_j\), and a common coboundary changes all \(b_i\) by the same lift. If every pair discrepancy is zero, the cross-block gluing proof above gives a coboundary. This embeds the axis kernel into one line per parallel pair.

Conversely, for such a pair rescale its last vectors to a common \(s\) and take \(a_0\in A_i,\ b_0\in A_j\) with \(X_i a_0=X_j b_0=s\). Set \(f(g_j)=a_0\otimes s-s\otimes a_0\) and \(f(g_\ell)=0\) for \(\ell\ne j\). This is the explicit two-orbit cocycle and its \(b_j\) can be chosen as \(a_0\otimes b_0-b_0\otimes a_0\). Thus its only nonzero discrepancy is at the chosen pair, generating that line. It vanishes on every cyclic subgroup: either the chosen \(i\)-coordinate is nonzero and freeness on \(A_i\otimes A_i\) gives the primitive, or that coordinate is zero and the displayed \(b_j\) gives the primitive. All other generators fix those tensors. These classes attain the upper bound independently.
