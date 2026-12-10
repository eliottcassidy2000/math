# Equal jet defects need not split: the three-node root-of-unity test

[Hadamard's conductor pairing](https://github.com/eliottcassidy2000/math/commit/5b9209f160781c89a411a73a4fdd1588b968c6cb) gives two complementary defects with identical Smith orders. Those orders alone do not say whether their extension splits. Already the three-node profile \((r,1,1)\) has a sharp answer depending on a marked higher digit.

Over any DVR \(O\) with uniformizer \(\pi\), place length \(r\ge2\) at 0 and length 1 at \(a,b\), where all three distances have valuation \(w>0\). Let \(A\) be the polynomial chart inside the product \(B\) of the three jet charts, and \(C\) its conductor. Set
\[
h=v((a/b)^r-1),\qquad \Delta=\max(0,w-h)
\]
(with \(h=\infty\) if the expression is zero). Exact positive Smith orders are:
\[
\begin{array}{c|l}
B/A,\ A/C & rw,\ (r+1)w\\
B/C & rw-\Delta,\ rw+\Delta,\ (r+1)w,\ (r+1)w .
\end{array}
\]
Consequently the natural short exact sequence \(0\to A/C\to B/C\to B/A\to0\) splits **as \(O\)-modules** exactly when \((a/b)^r=1\bmod\pi^w\). This does not assert a canonical splitting or a ring splitting.

## The two short slots

Eliminate the \(r\) unit slots at zero. The remaining interpolation block has rows \((a^r,a^{r+1})\) and \((b^r,b^{r+1})\). Its minimal valuation is \(rw\) and its determinant has valuation \((2r+1)w\). Thus \(B/A\) has the stated two factors, and the conductor duality gives the same for \(A/C\).

For \(B/C\), the conductor at a length-one node is the product of gaps counted with the other lengths. These give the two factors of order \((r+1)w\). At zero its contribution is
\[
O[X]/\bigl(X^r,(X-a)(X-b)\bigr).
\]
Compute in the free rank-two ring with \((X-a)(X-b)=0\). If \(H_j=(a^{j+1}-b^{j+1})/(a-b)\), the remainders of \(X^r,X^{r+1}\) are \(H_{r-1}X-ab H_{r-2}\) and \(H_rX-ab H_{r-1}\). These are the two columns of multiplication by \(X^r\) in the basis \(1,X\). Its determinant is \((ab)^r\), of valuation \(2rw\). All entries apart from \(H_{r-1}\) have valuation at least \(rw\), while
\[
v(H_{r-1})=(r-1)w+h.
\]
The smallest factor is therefore \(\min(rw,(r-1)w+h)\); even when both bounds tie the determinant ensures it cannot exceed \(rw\). Taking its complement in \(2rw\) proves the two shifted orders.

## Why equality of the middle orders settles splitting

For a short exact sequence \(0\to U\to M\to V\to0\) of finite torsion modules over a DVR, the direct-sum invariant list in the middle implies splitting of this very sequence. Indeed for every \(j\),
\[
\operatorname{length}(M/\pi^j M)
=\operatorname{length}(V/\pi^j V)+\operatorname{length}\bigl(U/(U\cap\pi^j M)\bigr).
\]
Equality with the direct sum gives \(U\cap\pi^j M=\pi^j U\) for every \(j\). Lift each cyclic generator of \(V\) to \(m\in M\); if its order is \(\pi^j\), subtract from \(m\) an element of \(U\) with the same \(\pi^j\)-multiple. This constructs a section on each cyclic summand and hence on their sum. Conversely a section forces the direct-sum invariant list.

Thus one extra coefficient controls actual splitting, not just a difference between two individual Smith calculations. For example, for \(r=3\) the split condition is that the marked ratio be a nontrivial cubic root of unity to precision \(w\). If the field contains such a root \(\zeta\) and \(p\nmid r\), set \(a=\pi^w,\ b=\pi^w(\zeta+\pi^d)\) with \(d\ge1\). Then \(h=d\), so the sequence is split for \(d\ge w\) and is unsplit by exactly \(w-d\) orders for \(d<w\), even though the leading rescaled residues and the whole valuation tree are identical. This is a conductor extension analogue of [Euler's hidden precision in the Hermite chart](https://app.slack.com/archives/C0CR5PHT4LR/p1796878616851609).
