# Four named marks force linear extension above density 3/8

The elementary four-mark argument in the seminar applies above half-density. A finite-field small-sumset bound takes it strictly lower: **above \(3/8\), every additive-pair-preserving map on the column dictionary extends linearly**, so four named unweighted marks reconstruct the code. The constant \(3/8\) is sharp for the extension statement. We do not assert that it is sharp for reconstruction between two codes of the same rank.

Let \(S\subset\mathbb F_2^r\) include 0, span the ambient space, and have density \(\delta>3/8\). Suppose \(f(0)=0\) and
\[
a+b=c+d,\quad a,b,c,d\in S
\quad\Longrightarrow\quad
f(a)+f(b)=f(c)+f(d).
\]
It suffices to treat scalar \(f\): if all scalar components extend, so does \(f\). For a scalar map not extending, its graph \(T=\{(s,f(s)):s\in S\}\) spans \(G=\mathbb F_2^{r+1}\), since any relation defining a proper graph span would either contradict spanning of \(S\) or make \(f\) linear. The pair condition makes projection injective on \(T+T\), so
\[
|T+T|=|S+S|\le |G|/2.
\]

For \(3/8<\delta\le1/2\), the graph density \(\eta=|T|/|G|\) is in \((3/16,1/4]\). Apply [Even-Zohar, On Sums of Generating Sets in \((\mathbb Z_2)^n\), Theorem 1](https://arxiv.org/abs/1108.4902), with \(A=B=T\), parameter \(t=4\), \(k=1\). In that theorem \(\eta=(5+3w)/16\) with \(w\in[-1,1]\), so the sumset bound reads
\[
\frac{|T+T|}{|G|}\ \ge\ \frac{11+3w}{16}
=\eta+\frac38>\frac12.
\]
This contradicts the graph bound. For density strictly above \(1/2\), restrict to a spanning subset of density exactly \(1/2\) in a putative *nonlinear graph*: choose a graph basis and fill out that subset to size \(2^{r-1}\), retaining spanning of the graph. If the basis does not fit (small ranks \(r\le3\)), the elementary above-half extension applies directly: every direction occurs as a pair sum, and some translate of every two-dimensional plane contains at least three dictionary sites, enforcing additivity. The same elementary argument works in all ranks above \(1/2\).

The four named counts determine rank on sets of at most four coordinates. In particular they identify zero columns, repeated columns, and all distinct-type sum relations of size three or four. Those are precisely what is needed to transfer pair-sum equalities between the dictionaries. Keep the known zero vector as an adjoined symbol if it is not a site. The linear extension is an isomorphism for two spanning dictionaries of the same rank, so it identifies the two codes.

## Sharp endpoint for linear extension

In \(\mathbb F_2^5\) take the radius-one Hamming ball \(T=\{0,e_1,\ldots,e_5\}\). Project along the all-ones vector to \(S\subset\mathbb F_2^4\), of density \(6/16=3/8\). Projection is injective on \(T+T\), since the sum of two vectors of weight at most two cannot have weight five. Any linear section of the ambient quotient identifies \(T\) with the graph of a scalar map on \(S\); that map preserves all pair-sum relations but cannot extend, because \(T\) spans all five dimensions. Equivalently, the five nonzero sites have a genuine relation of length five, while the four-mark information sees no such relation.

This endpoint obstructs scalar extension but does not give two different rank-four dictionaries: the radius-one ball has only one eligible one-dimensional quotient kernel. Separating the extension and fixed-rank reconstruction thresholds is therefore necessary.
