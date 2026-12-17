# Repeated primes in the proper-row zero wedge: exact two-threshold reduction

This extends the [squarefree quota proof](https://github.com/eliottcassidy2000/math/blob/ff86770152140f9d66974c048fd1823b5fa43d49/research/squarefree-zero-wedge-proper-row-sharp-bank-arbitrary-primes.md). Both the unit row and the full-modulus row are removed. Each column of type u tests u|d; its physical multiplicity is φ(u)/2 for u>2 and one for u=2. Let r=2t+s+1 for t substitutions and s known erasures. Assume n has at least two distinct prime factors, and pq<n for every distinct pair p,q (this excludes only squarefree semiprimes in this statement).

**Theorem.** The exact optimum is the optimum for the squarefree prime-support problem with the same prime and pair capacities, **plus r times the number of higher prime-power thresholds** Σ_p(e_p−1). It is feasible iff each higher threshold p^k (2≤k≤e_p) has ≥r physical columns and the support problem is feasible. No mixed column involving a higher exponent is needed, for any r.

The support optimization here means minimize Σ_p x_p+Σ_{p<q}y_{pq} subject to
```
x_p+x_q ≥ r,
x_p+y_{pq} ≥ r, x_q+y_{pq} ≥ r,
```
and the true physical bounds on x_p and y_{pq}. It is exactly the squarefree formula when the prime support has at least three elements. The same quota system applies for two elements when pq<n: the repeated-exponent modulus retains pq as a proper row and the squarefree pq does not.

**Necessity.** For higher k, rows p^(k−1), p^k are proper nonunits. The only separating type is p^k. For distinct p,q the incomparable rows p,q can be separated only by singleton columns. The pair of rows q,pq can be separated only by types p and pq, while p,pq forces the dual constraint. These are disjoint lower-bound requirements on the different physical column types.

**Sufficiency.** If a row pair differs in membership of any higher pure-power threshold, its r physical copies suffice. Otherwise their exponents either coincide or differ only 0 versus 1. If their prime supports are incomparable, choose one prime from each difference and use the singleton quota. If the supports are comparable, use a new prime p and a retained prime q, which exists because the lower row is a nonunit. Both the singleton p and the pair pq distinguish the rows. Equal supports with all higher thresholds equal imply identical rows. Thus the lower bound is attained whenever the named capacities allow it, and the code uses only singleton thresholds, higher thresholds on one chain, and products of two first thresholds.

One example in the first 42 is 36=2²·3². At distance two, choose both singleton columns (types 2 and 3), one type 6, two type 4 and two type 9. The physical type-4 multiplicity is only one, so this abstract seven-column construction cannot be realized: one erasure is impossible. At 75=3·5², distance two is feasible: the singletons require (1,1) and one paired column (or a different equal-cost choice if capacities permit), plus two type-25 columns; the optimum is five. These examples separate valuation depth from prime-support quotas.
