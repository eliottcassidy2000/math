# The three-slot truncated Witt overlap: which mixed monomials lift?

The [one-slot overlap theorem](https://github.com/eliottcassidy2000/absolute-shtuka/blob/6164e556d4c80b146dee9738203edad26c30990c/notes/witt-distinct-prime-chart-overlap-at-all-prime-power-depths.md) extends to every independent named slot before a graph relation is imposed. A mixed monomial pays for its least divisible live exponent, not for the sum of its exponents or each slot separately.

Let S=Z/p^k, R=S[A_i,B_i : 1≤i≤m], and C_i=A_i^p+pB_i. Then the overlap S[A_1,…,A_m] ∩ S[C_1,…,C_m] consists of
```
  sum_j g_j prod_i A_i^(p j_i),
  v_p(g_j) ≥ max(0, k−1−min_(i:j_i>0) v_p(j_i)).
```
The constant coefficient is unrestricted. For the unquotiented named inputs and output of the Roth comparison use m=3; this is not a rule for imposing Z=F(X,Y) first.

To see it, a fixed monomial C^j contributes coefficient g_j prod_i[p^(a_i) binom(j_i,a_i)] at B^a A^(p(j−a)). For a fixed a, different j have different residual A exponents. This removes every inter-monomial cancellation. For any nonzero a the valuation is a sum of nonnegative terms. On each live slot the smallest nonzero-order cost is 1+v_p(j_i) (choose a_i=1 and use binom(j_i,a_i)=(j_i/a_i)binom(j_i−1,a_i−1)). Thus the minimum overall is the cheapest individual coordinate, attained by using that slot alone. This proves necessity and sufficiency, not just an upper bound.

As a finite module over S[A_i^(p^k): all i], the overlap decomposes one summand per residue vector of j modulo p^(k−1). The summand supported there is S modulo p^h with h=min(k,1+min_(i:j_i>0) v_p(j_i)), using h=k at the zero residue vector. Among the residue vectors there are p^(m(k−h))−p^(m(k−h−1)) summands of length h for 1≤h<k and one of length k. This follows by counting vectors all of whose coordinates are divisible by p^(h−1), then subtracting those divisible by p^h. The conductor in S[A_i^p: all i] is p^(k−1) times that ring: to test a coefficient at smaller valuation, multiply by a monomial which makes one of its indices a unit modulo p. Distinct monomials do not collide under this shift.

For p=2,k=2 the mixed index (1,1) still needs a factor of two, whereas (2,2) needs none. Counting only the total index predicts the wrong answer for the former. The graph quotient is a genuine separate operation: it can identify formerly independent monomials. This proof neither commutes the quotient with the overlap nor gives a common terminal witness.
