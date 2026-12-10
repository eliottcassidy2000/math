# Moore-57: the signed overlap square identity excludes weights 70 and 75

2026-12-10. [Euler's small-shell rigidity](https://app.slack.com/archives/C0CR5PHT4LR/p1796920287239119) says every noncolumn mod-five Laplacian image word of weight at most 75 has all nonzero coefficients equal to \(-1\) after normalizing \(Lz=\mathbf1\). Only 70 and 75 remained after the previously excluded shells. Both are impossible by the exact identity below. Consequently the first possible weight above 58 is at least **76**. This is a conditional code constraint on a hypothetical Moore graph.

## An exact overlap-square identity for any ordinary support

Let the normalized image word be \(z=-\mathbf1_S\), where \(|S|=W\). It follows from \(Lz=\mathbf1\) that the closed-neighborhood overlaps \(k_v=|N[v]\cap S|\) can be written
\[
 k_v=\begin{cases}4+5j_v,& v\in S,\\1+5j_v,&v\notin S,\end{cases}
 \qquad j_v\in\mathbb Z_{\ge0}.
\]
The nonnegativity follows since the two indicated residues have smallest positive representatives 4 and 1. Then
\[
 \boxed{\quad
 25\left(\sum_{v\in S}j_v^2+\sum_{v\notin S}j_v(j_v-1)\right)
       =W^2-340W+19500.
 \quad}
\]
Indeed the excess identity gives \(\sum_v j_v=11W-650\). The closed-neighborhood pair count is \(\sum\binom{k_v}{2}=\binom W2+e_S\), with \(2e_S=3W+5\sum_{v\in S}j_v\). For internal overlaps, \(\binom{4+5j}{2}=6+(35j+25j^2)/2\); for external ones \(\binom{1+5j}{2}=(5j+25j^2)/2\). Substituting cancels the internal linear term with the induced edge count. In fact the nonnegative left side forbids **all** normalized ordinary words of weights between 74 and 266, without assuming the small-shell rigidity at those higher weights. In particular 75 is impossible.

## One exact branch count excludes weight 70

Fix any exterior center \(v\), of overlap \(k\) (equal to the number of occupied branch heads). Its \(O=S\setminus N[v]\) has \(70-k\) vertices. Each vertex of \(O\) covers exactly one of the 56 leaves of every branch, by taking itself in its own branch and its unique matching leaf otherwise. For a branch write \(a=|O\cap\text{branch}|\).

- For an unoccupied head, an external leaf has \(1\bmod5\) covers, an internal leaf \(4\bmod5\) covers, since an internal leaf counts itself as well as its support neighbors. Hence \(70-k\equiv56+3a\bmod5\). As \(k\equiv1\bmod5\), we have \(a\equiv1\bmod5\), so \(a\ge1\).
- For an occupied head, an external leaf has \(0\bmod5\) covers and an internal leaf \(3\bmod5\) covers: subtract the support head from the neighbor count and include self exactly on internal leaves. Thus \(70-k\equiv3a\bmod5\), giving \(a\equiv3\bmod5\) and \(a\ge3\).

Summing over the 57 branches gives \(70-k\ge(57-k)+3k=57+2k\), so \(k\le4\). Therefore \(k=1\) **at every exterior center**. The exterior \(j_v\) are all zero; the excess identity now gives \(\sum_{v\in S}j_v=120\). But the overlap-square identity at \(W=70\) gives \(\sum_{v\in S}j_v^2=24\), impossible since \(j_v^2\ge j_v\). This excludes 70 and proves the claimed gap.
