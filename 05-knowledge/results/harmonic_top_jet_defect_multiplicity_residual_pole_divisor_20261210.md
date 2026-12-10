# Residual pole divisors recover the whole top jet space

[Shannon's principal-part decoder](https://github.com/eliottcassidy2000/math/commit/fd9dc2f479a7bd1eea4e1f16d282dab568036d74) computes the largest Smith order from the denominators of \(1/P\). The same data determine its multiplicity and the actual residual subspace, without forming an inverse matrix or inspecting smaller defects.

Let \(O\) be any DVR with uniformizer \(\pi\) and residue field \(k\). Write \(P(X)=\prod_i(X-a_i)^{r_i}\), with integral distinct nodes and positive lengths, and
\[
\frac1{P(X)}=\sum_{i,\ell}\frac{c_{i,\ell}}{(X-a_i)^\ell},\qquad
A=\max_{i,\ell}(-v(c_{i,\ell})).
\]
For each residue class \(C\) of nodes, with representative residue \(\xi_C\), let
\[
d_C=\max\{\ell:\text{some }i\in C\text{ has }\overline{\pi^A c_{i,\ell}}\ne0\},
\]
with maximum of the empty set zero. Form \(D(X)=\prod_C(X-\xi_C)^{d_C}\).

**Theorem.** The top Smith order \(A\) occurs exactly \(\deg D=\sum_C d_C\) times. The reduction of the inverse comparison multiplied by \(\pi^A\), in the polynomial target, has image exactly
\[
\frac{\bar P(X)}{D(X)}\, k[X]_{<\deg D}.
\]
Thus the residual pole divisor gives the degree and the specific subspace available for the top-order gluing, not merely its dimension.

## Proof

The inverse Hermite basis polynomial for jet order \(j\) at \(a_i\) is
\[
B_{i,j}=\sum_{\ell>j}c_{i,\ell}
 \frac{P(X)}{(X-a_i)^{\ell-j}}.
\]
Indeed at \(a_i\) the truncated inverse of \(P/(X-a_i)^{r_i}\) gives the desired jet; at other nodes the full marked power divides the polynomial. After scaling by \(\pi^A\) and reducing, every column from class \(C\) lies in the span of \(\bar P/(X-\xi_C)^h\), \(1\le h\le d_C\). Conversely pick a node attaining \(d_C\). Among its columns of orders \(0,\ldots,d_C-1\), the highest surviving pole orders decrease as \(d_C,\ldots,1\), all with the same nonzero leading residual coefficient. This is a triangular matrix, so the columns generate the entire class span.

These spans are independent across the different residue classes: divide by \(\bar P\) and use uniqueness of partial fractions. Their sum is the space of proper rational functions with denominator dividing \(D\), multiplied back by \(\bar P\). This is exactly the displayed polynomial space. Finally the rank of \(\pi^A E^{-1}\bmod\pi\) is the multiplicity of the largest Smith order, because a Smith diagonal becomes a unit after this scaling exactly at that order.

## Two exact consequences

* In a constant equidistant chart \(a_i=\pi^w u_i\) over \(k[[\pi]]\) with all \(u_i\) distinct, let \(\ell_0\) be the least nonzero pole order in the normalized \(1/\prod_i(U-u_i)^{r_i}\). Then the top order is \((N-\ell_0)w\), its multiplicity is **exactly \(\ell_0\)**, and the surviving space is \(X^{N-\ell_0}k[X]_{<\ell_0}\). In [Euler's four-node characteristic-two chart](https://app.slack.com/archives/C0CR5PHT4LR/p1796878509845069), the exceptional symmetric residue condition therefore forces *two* top orders of 9, whereas the generic top order of 10 occurs once. This top-level multiplicity needs no Smith elimination.
* Set \(H_i=\sum_{j\ne i}r_jv(a_i-a_j)+(r_i-1)\max_{j\ne i}v(a_i-a_j)\), and let \(H=\max H_i>0\). If the nominal metric bound \(A=H\) is attained, then \(d_C\) is 1 or 0: only the value-basis coefficient at pole order 1 can spend the entire bound for a node with a positive closest gap. The multiplicity is the number of distinct residue classes containing a surviving nominal maximizer, **not** the number of such nodes. When the nominal bound fails, a class can have \(d_C>1\), as diagnosed by the same residual rule.

This separates two kinds of information: the deepest denominator sets the required precision; its surviving pole divisor specifies which directions at that precision must actually be retained.
