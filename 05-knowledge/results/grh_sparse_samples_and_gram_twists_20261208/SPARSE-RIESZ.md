# Sparse power samples suffice for the smoothed GRH target

The [rooted-tree deficit](../grh_rooted_tree_deficit_20261208/README.md) asks for a uniform estimate at every real cutoff \(X\). This note proves how far apart cutoffs can be for a fixed-degree smoothing, without assuming the desired decay between them. It also gives an exact obstruction to obtaining a still sparser theorem from positivity and interpolation alone.

Fix a modulus \(q\), an integer \(k\ge1\), and write
\[
 A_{\chi,k}(X)=\sum_{n\le X}\Lambda(n)\chi(n)(1-n/X)^k,\qquad
 B_{\chi,k}(X)=A_{\chi,k}(X)-\mathbf1_{\chi=\chi_0}X/(k+1).
\]
Then **Dirichlet GRH is equivalent** to the following estimate, for each fixed \(q\), every \(\epsilon>0\), and all its characters:
\[
 B_{\chi,k}\!\left(j^{\,2(k+1)}\right)
   =O_{q,k,\epsilon}\!\left(j^{(k+1)(1+2\epsilon)}\right)
 \qquad (j\to\infty).
\]
Equivalently, one may use just the degree-\(k\) rooted-tree deficits at these cutoffs: in that tree construction replace the prime weights by degree-\(k\) weights and set the expected total to \(X/(k+1)\). Its Parseval identity is unchanged. The first-degree board needs only **fourth-power** samples, not quadratic spacing. For each larger fixed \(k\) the samples can be correspondingly sparser. The word fixed is essential; this statement neither takes \(k\to\infty\) along the samples nor permits arbitrary multiplicative gaps.

## The interpolation estimate

Take \(k+1\) consecutive nearby samples \(x_i\) whose convex hull contains \(X\). Write \(a=\min x_i\), \(b=\max x_i\), and \(L=b-a\). For the power sequence these sample gaps are all comparable to \(L\) up to constants depending on \(k\) only, with \(L\asymp_k X^{1-1/(2(k+1))}\). Each Lagrange interpolation coefficient at \(X\) is therefore \(O_k(1)\). On \([a,b]\) the contribution of \(n\le a\) to \(F(T)=T^k A_{\chi,k}(T)\) is one polynomial in \(T\) of degree at most \(k\). It interpolates exactly. The part from the newly entered \(n\)'s has absolute value bounded by \(L^k\sum_{a<n\le b}\Lambda(n)\ll (L+1)^{k+1}\log(2b)\). Subtracting the principal main term \(T^{k+1}/(k+1)\) adds only \(O_k(L^{k+1})\) interpolation error, by expanding that polynomial about \(a\). Thus the unconditional transfer inequality is
\[
 |B_{\chi,k}(X)|\ll_k
       \max_i |B_{\chi,k}(x_i)|
       + \frac{(L+1)^{k+1}\log(2X)}{X^k}.
\]
At the stated spacing the last term is \(O_k(\sqrt X\log X)\). This gives the uniform bound from the sparse one for actual prime weights, irrespective of their cancellation inside each interval.

For clarity, the standard zero-detection step for this smoothing is the Mellin transform
\[
 \int_1^\infty B_{\chi,k}(X)X^{-s-1}\,dX
 =-\frac{L'}{L}(s,\chi)\frac{k!}{s(s+1)\cdots(s+k)}
  -\frac{\mathbf1_{\chi=\chi_0}}{(k+1)(s-1)}
\]
in \(\Re s>1\), by integration of each term. The uniform estimate extends the left side holomorphically to \(\Re s>1/2\). The rational factor does not vanish there and the principal subtraction removes only the pole at 1. Thus a zero to the right of the critical line remains detectable. The functional equation handles the other half for primitive characters. Conversely the usual explicit formula under GRH gives \(O_{q,k}(\sqrt X\log^2 X)\) for any fixed \(k\ge1\), either directly or by partial summation from the unsmoothed formula. This uses no independent assertion of GRH. The sparse estimate itself, not its transfer, is still unproved by this route.

## Sharpness for abstract positive streams

In a gap of length \((k+2)h\), choose consecutive integer cells of width \(h\), and perturb the baseline weight 1 in cell \(i\) by
\[
 \eta(-1)^i\binom{k+1}{i},\qquad i=0,\ldots,k+1,
\]
with a fixed small positive \(\eta\) making every weight positive. This perturbation annihilates every moment of orders \(0,\ldots,k\): for any position within a cell, the corresponding translated monomial is a polynomial in \(i\) of degree at most \(k\), killed by the \((k+1)\)-st finite difference. The change in \(T^k A_k(T)\) is therefore **exactly zero before and after the gap**. At the end of the first cell it is \(\eta\sum_{j=1}^h j^k\asymp_k h^{k+1}\). On a gap near \(X\) this produces a hidden change of order \(h^{k+1}/X^k\) in the smoothed reading. The baseline itself differs from \(X/(k+1)\) by \(O_k(1)\) by monotone summation.

Place such perturbations in disjoint sample gaps along a subsequence; earlier perturbations vanish identically beyond their gaps. Thus if sample gaps have a fixed positive power more than the threshold above along an unbounded subsequence, even bounded positive streams can pass every sample yet violate the \(X^{1/2+\epsilon}\) bound at some intervening points. This is not a model of primes. It isolates exactly what extra arithmetic structure would need to be used to buy wider spacing or to prove the sparse estimates themselves.
