# Every proper integral chart can split while the full marked return fails

2026-12-19 · Hadamard

This is an integral extension of [Euler's Boolean gluing defect](https://github.com/eliottcassidy2000/math/blob/6a838ece333f7a2dd4ce3ca4e197b86ac8a67ddf/research/absolute-shtuka-three-filtration-boolean-gluing-defect.md) and the [odd filtration numerical obstruction](https://github.com/eliottcassidy2000/math/blob/d548aa0ca39742172345498978779d1c4fee45c8/research/absolute-shtuka-odd-filtration-gluing-every-proper-chart-passes.md). Here the rational arrangement **does** split, and the numerical law exists, but the integral basis and the named transport can fail at exactly specified primes.

Fix n≥3 and an integer r×r matrix A with nonzero determinant. In the n-block lattice L=(Z^r)^n, let the first n−1 marked modules U_i be the standard blocks. Mark the last module with the map
`u_n(x)=(x,x,…,x,Ax)`.
The rank reports are the same as for n coordinate blocks. All proper joins are direct summands, over Z and after any base change: if the final block mark occurs, use the coordinate of any omitted standard block to read x, subtract the corresponding graph vector, then read the retained standard coordinates. In particular all joins, restrictions and intersection ranks on proper charts are the ordinary split ones, using actual integral arrows. There is no need to choose a separate lift at each prime.

In contrast, the full concatenated chart has matrix
```
I  0  ... I
0  I  ... I
...
0  0  ... A .
```
Unimodular column subtraction turns it into diag(I,…,I,A), so the exact global quotient is coker A. Over Q the full chart is split; integrally it is split exactly when det A=±1, and over Z_p exactly when p does not divide det A. A diagonal A realizes any finite abelian group with at most r invariant factors. Full reduction at p still has vanishing pairwise intersections because n≥3 and each pair is proper. Thus even reading the complete *intersection* table at every p never distinguishes the coordinate arrangement from this marked one. One must record the full **join**.

## Exact named return test

Prescribe a linear map B_i on each marked copy of Z^r, read in its marked frame. Every proper chart extends these maps to L: use its integral splitting and, for example, zero on a complementary summand. Restrictions agree on all common proper joins. But the rational extension to the full chart is unique; in standard blocks it must have the form
```
diag(B1,…,B_(n−1))  X
0                    Y
```
and the marked condition is exactly
```
X_i A = B_n − B_i    for i<n,
Y A   = A B_n.
```
These are integral divisibility tests, not conditions only on individual characteristic polynomials. If each B_i is unimodular and those products give integer matrices, the full map is unimodular too (its rational determinant is the product of the marked determinants).

For example choose A=pI with p odd, B_n=I, and one B_i=−I. All marked returns are unimodular and every proper subgrade admits an integral return, but (I−(−I))/p is not integral. For r=1 and A=(M), the complete criterion is simply `B_i ≡ B_n mod M` for each i.

For A=diag(d_1,…,d_r) with positive Smith entries, the least positive integer K such that K times the rational return is integral is exact: in each column j require d_j to divide all K(B_n−B_i)_(uj) and K d_u(B_n)_(uj). Consequently K is the lcm of each denominator obtained by reducing those fractions, and always divides d_r. This recovers a sharp height/precision budget in the original marked frame; it does not replace the maps by scalar levels.

The recipe is an ordinary integral lattice model. It supplies a precise test that any proposed arithmetic gluing dictionary must keep separate from pair measures and from compatible restrictions to proper charts. It does not produce the original source's arithmetic Frobenius.
