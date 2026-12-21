# Two Fermat ruling extensions can collide at every uniform multiple

The [two-ruling inverse failure](https://github.com/eliottcassidy2000/math/blob/42bc94b72ab1e18fa2d6bdaad85959bc846d15eb/research/euclid-hodge-fermat-two-ruling-smith-inverse-failure.md) gave two inequivalent marked extensions separated by doubling both rulings. Here is a pair for **every prime \(p\)** that no uniform integer multiplier can separate. Multiplying just one ruling does separate it.

Let \(T=C_p e\oplus C_{p^2}f\), and let \(Q=C_p\bar A\oplus C_{p^2}\bar B\). In \(M=\mathbf Z A\oplus\mathbf Z B\oplus T\), put two relation rows in each of the following orders:
$$
\begin{array}{c|cc}
 & \text{first ruling}&\text{second ruling}\\\hline
L & pA-e & p^2B-pf\\
R & pA   & p^2B-e .
\end{array}
$$
The old group injects in either quotient, and in either case the free-coordinate quotient is \(Q\). These presentations occur on complex Fermat models by the [multiple-ruling realization theorem](https://github.com/eliottcassidy2000/math/blob/b06c2586ea8a28f870d8895a5ba1151c15ba5846/research/euclid-hodge-fermat-multiple-rulings-arbitrary-abelian-extensions.md).

## Why no uniform multiple detects the difference

Before multiplying, both resulting abstract groups are \(C_p\oplus C_{p^2}\oplus C_{p^3}\). For \(L\), the \(A,e\) block is \(C_{p^2}\), and the \(B,f\) block has Smith factors \(p,p^3\). For \(R\), the \(A\), \(f\), and \(B,e\) blocks have orders \(p,p^2,p^3\).

Now multiply both ruling relations by the same positive integer \(n\). At \(p\), if \(p\nmid n\) multiplying the rows by a local unit makes no change. If \(p\mid n\), all three torsion labels \(e,pf,0\) appearing in the table are killed. The two multiplied relation lists are then literally identical. At any other prime the old group is zero and both lists have the same free-coordinate coefficients. Thus the Smith groups agree for **every** \(n\), not merely for the first few powers of \(p\). For \(r=v_p(n)\ge1\), the common \(p\)-part is \(C_p\oplus C_{p^2}\oplus C_{p^{r+1}}\oplus C_{p^{r+2}}\).

## A canonical obstruction to equivalence

For either extension \(0\to T\to E\to Q\to0\), the connecting map
$$
\delta: Q[p]\longrightarrow T/pT,\qquad \delta(q)=p\widetilde q\bmod pT
$$
is well-defined, since changing the lift \(\widetilde q\) changes the result by \(pT\). Its restriction to the characteristic line \(Q[p]\cap pQ=\langle p\bar B\rangle\) is an invariant even when automorphisms of both end groups are allowed. For \(L\) it is zero: \(p(pB)=pf\in pT\). For \(R\) it is nonzero: \(p^2B=e\notin pT\). The embeddings therefore are inequivalent even after forgetting all end-group names. The lost datum is not merely where labels were written.

## One asymmetric read suffices

Multiply only the first ruling by \(p\), with the second unchanged. Then \(L\) gives \(C_p^2\oplus C_{p^2}\oplus C_{p^3}\): the independent pieces are \(e\), \(A\), and the old \(B,f\) block. For \(R\) this gives \(C_{p^2}^2\oplus C_{p^3}\), from the independent \(A\), \(f\), and \(B,e\) pieces. Their \(p\)-ranks already differ, four versus three. Multiplying only the second ruling instead swaps these two Smith answers.

In particular, at \(p=2\) the old and quotient groups each have order eight; every simultaneous doubling ladder misses the difference, whereas doubling just the first ruling detects it. This is a statement on the complex Fermat presentations, not transport to the pinned residue.
