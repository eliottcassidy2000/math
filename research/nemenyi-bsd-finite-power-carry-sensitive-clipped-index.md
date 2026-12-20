# Finite-power auxiliary index with a carry-sensitive clipped bound

Combine the [clipped finite-power staircase bound](https://github.com/eliottcassidy2000/math/blob/ac8761c6950866e8c883abc14d42cea1ce5468e9/research/erdos-bsd-finite-power-staircase-lower-bound-no-intercept-assumption.md) with the [two-term actual-power witness](https://github.com/eliottcassidy2000/math/blob/43b120367f8c000ee3139722dfda6bac737055e3/research/nemenyi-bsd-simplex-automatic-cancellation-binomial-obstruction.md). Now the local requirement is that every form in a monomial staircase have its **actual** K-th power in (q^X, Φ^Y), rather than termwise inclusion. No bound on the staircase's intercepts is needed.

For each integer 0≤v<X let G_v be the largest gap in the sorted list of l in [0,K] with v_q(binomial(K,l))≤v. The list includes both endpoints. The number of forbidden exponent pairs is at least
```
             max_v  2 (X−v) Y / (K+G_v)^2.
```
In a complete page model multiply by the number of coefficient slots per page. At the coarsest level G_v=1 for v=floor(log_q(K+1)), when this budget is below X, so one loses at most that many digits from X in the earlier lower bound. The optimized form keeps the option of using fewer carry digits at the price of coarser rounding.

## Proof

Fix v and normalize the coordinates by x=(X−v)/K and y=Y/K. For beta<K/(K+G_v), retain only allowed monomials in the normalized square [0,2 beta]^2. If their convex hull meets [0,beta]^2, take a point minimizing the sum of its coordinates there. It lies on a vertex or edge of the convex hull, and is a combination of at most two retained monomials. If their page indices coincide, choose the one with smaller q-adic exponent and its K-th power alone violates the target. Otherwise use the sum of the two monomials as the form. Round the second monomial's mixing number to the nearest member l of the low-carry list, changing each normalized coordinate of the average by at most beta G_v/K. Both coordinates are still below 1. Its mixed coefficient occupies a distinct page and its carry valuation is at most v. Thus the term lies below both original cutoffs even after actual expansion, a contradiction.

Consequently a separator through (beta,beta), with nonnegative normal, excludes the open lower half of the clipped square. It has area 2 beta² in normalized units. Rounding down injects this region into forbidden lattice cells with volume at most 1/(xy) each. Let beta increase to K/(K+G_v). In a degree-bounded implementation the argument uses only the clipped page range; it does not assert that an arbitrary source lattice projects onto every power page.

## Exact carry spacing at two useful rungs

* **Zero carry.** Write K=∑ k_j q^j. By Lucas, the allowed l have each digit at most k_j. Consequently
`G_0 = max_(j:k_j>0) (q^j − (K mod q^j))`.
Indeed the gaps are exactly the changes from all lower admissible digits at maximum to all zero when an allowed j-th digit is incremented. In particular K=q^e−1 gives G_0=1, and no carry loss is needed.
* **Pure power.** If K=q^e, then for 0<l<K one has v_q(binomial(K,l))=e−v_q(l): use binomial(K,l)=K/l times binomial(K−1,l−1), whose latter factor is prime to q by Lucas. Thus for 0≤v≤e, G_v=q^(e−v). The bound becomes max_v 2(X−v)Y/(K+q^(e−v))², using v<X. This gives an exact tradeoff rather than counting every binomial as equally costly.

The perspective is a digital analogue of the [Zeckendorf chamber bounds](https://github.com/eliottcassidy2000/math/blob/8c8915f0b7161ed461fbd92eb755989b7b7367ec/research/hardy-zeckendorf-rule90-marked-chambers-fourth-power-sieve.md): the large geometric region is unchanged, but the positions of legal low-carry reads set the rounding resolution. This prices uniform staircase certificates for Chapter 15, not special auxiliary forms, nonmonomial lattices, or the global height transfer.
