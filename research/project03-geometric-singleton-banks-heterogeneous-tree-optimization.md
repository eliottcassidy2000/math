# Shortest geometric banks can save precision by unbalancing the time tree

Take R known roots 1,g,...,g^(R−1) with g a p-adic principal unit of infinite order, and assume g≡1 mod 4 if p=2. Read a coefficient polynomial of degree <R at node g^n, with target mod p^t. For distance d, take the shortest possible bank size N=R+d−1. The [uniform precision theorem for quartets](https://github.com/eliottcassidy2000/absolute-shtuka/blob/3ae4799a32f835c74f63cc1cce06be92d3c0a6e6/sources/project03-geometric-quartet-sharp-precision-for-singleton-bound.md) balances the residue tree. For *total heterogeneous precision*, that balance need not be optimal. Three binary geometric roots at distance four already need **eight extra bits on six reads**, versus **ten** on six consecutive reads. One more unit of physical height permits the saving.

## Cost of a specified bank

Let n_j(i) be the number of bank times equal to time i modulo p^j, including i itself. The exact least precision exponent at that time is
```
t+(R−1)v_p(g−1) + Σ_(j≥1) min(R−1,n_j(i)−1).
```
At the shortest size, every R-subset must recover (and that condition suffices for distance d). In each such subset Lagrange inversion gives the individual requirement t+v_p(prod_(l≠i)(g^i−g^l)), since the numerator is monic. Necessity at a shortened precision P follows by scaling the Lagrange column by p^max(P,loss): this gives an integral coefficient change with a leading coefficient nonzero mod p^t but zero reported difference on those R reads. Principal-unit lifting separates the common term (R−1)v_p(g−1) from the time differences. Select the R−1 other times with largest valuations v_p(i−l). Since their deep residue neighborhoods are nested, this realizes all the minima in the sum simultaneously.

## Exact tree optimization at unrestricted height

Write F(m)=m min(R−1,m−1) for m≥1 and F(0)=0. Summing the per-read valuation over the bank, each nonroot residue subtree with m times contributes F(m). Thus, after subtracting the common t+(R−1)v_p(g−1) per read, the optimal total is V(N), with V(0)=V(1)=0 and
```
V(n) = min Σ_(l=1)^p [F(m_l)+V(m_l)],
       over Σ m_l=n, 0≤m_l<n.
```
Unary levels can be omitted: below a unary level, relabel the later digits one level earlier, deleting a nonnegative F(n) term without affecting any other branch. Conversely any minimizing split tree yields distinct integer time labels by reading its digits from low to high. This optimizes the actual sum of precision exponents, allowing below-clean reads if their exact local inverse losses permit them. It also yields a finite computation by partitioning n among at most p children rather than searching time sets.

For p=2 and R=3, the optimal values V(1),...,V(6) are 0,0,2,4,8,14. At n=6 the split 2+4 yields 14 while the balanced 3+3 yields 16. Use times {0,2,4,6} and {1,3}. The four even reads each need two bits above clean; the two odd reads need none. At height ≤5 the only six distinct times are 0,...,5, and the profile costs ten. Hence height 6 is sharp for the best six-read bit budget. Both budgets correct one wrong reply plus one flagged erasure, for which d=4.

In the [two-root prefix-code model](https://github.com/eliottcassidy2000/math/blob/a35c06fc47befcacaa48a416e01d398d52767014/research/project03-two-root-optimal-heterogeneous-precision-kraft-law.md), tree capacity balances a sum of cylinder measures. Here the per-level cost F changes from quadratic to linear at saturation: minimizing the maximum loss and minimizing the sum of individual losses are distinct. These are interpolation-bank results, not noisy guarantees for the Lean theorem.
