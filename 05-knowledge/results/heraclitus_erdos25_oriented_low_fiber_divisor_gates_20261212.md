# Erdős #25: one-sided divisor gates on low fibers

This extends [Erdős's conditional fiber-energy transfer](https://github.com/eliottcassidy2000/math/commit/a71300ecf71a5c9c1178abcd1d925e3eddf758f7), using its original activated-integer convention. A covariance edge need not be charged to a gate carried by both rows. Direct the edge and pay through a receiving gate. This gives a uniform bound even when every row has arbitrarily many incoming labels and the compatible-overlap graph is complete. The unrestricted problem remains open.

In one residue fiber, write A_i=[a_i] modulo m_i for the quotient rows, and δ for their Haar union width. Use divisor gates G=[b] modulo e, eligible on rows they contain with e|m_i, and include each row's own gate. For each compatible noncoprime unordered pair, orient it i→j, and either leave it uncharged or assign one gate on the receiving row j of modulus e dividing g_ij=gcd(m_i,m_j). A gate containing j with e|g_ij also contains i by compatibility, but need not be listed or charged on i's side.

For a source i and one of its receiving gates G, let `u(i,G)` be the supremum of g_ij/e among edges assigned to that gate. Suppose
```
B = sup_i sum_G u(i,G) < ∞.
```
Uncharged pairs have ordered covariance budget S (as in the preceding fiber criterion; one may use the dual-weighted supremum instead of the 1/(m_i m_j) bound). The fractional cover cost satisfies
```
c ≤ (1+2B) δ/(1−δ) + sqrt(δ S/(1−δ))       (δ<1).
```
The charge B is per source, and no uniform bound is needed on the number of distinct gates incoming to a row.

## Proof and localization

For any dual weights z_i under the gate constraints, put Z=Σ z_i and W=Σ m_i z_i 1_(A_i). The own gates bound the diagonal variance contribution by Z. For directed edges out of i into the receiving gate G,
```
Σ_(i→j assigned G) (g_ij−1) z_i z_j
 ≤ u(i,G) z_i · e Σ_(j listed on G) z_j
 ≤ u(i,G) z_i.
```
Thus the variance is bounded by (1+2B)Z+S; incompatible pairs can only reduce it. Cauchy–Schwarz on the Haar union gives (1−δ)Z²≤δ Var W, which yields the stated bound by finite LP duality. Countable passage uses the same compactness argument as before: each physical row has only finitely many possible divisor gates, even though that finite number need not be uniformly bounded across rows.

The condition is stable under quotient fibers. At modulus Q a retained pair has quotient gcd g′=g/gcd(g,Q), and its chosen gate has e′=e/gcd(e,Q). The ratio can only go down because e|g. Keep inherited orientations, omit edges that have become coprime, and merge equal quotient gates. Then B does not increase. Leftover covariance may instead be estimated separately in each low fiber. Consequently a global uniform B with every edge charged is sufficient for Haar width to equal natural density, using the cofinal fiber proof of the preceding note. More generally one needs only the averaged low-fiber estimate with the local values B_F,S_F; fibers tending to full Haar width carry no covariance obligation.

## A dense structural separation

Use disjoint prime lists q_i,p_i, put d_i=q₁⋯q_i, and take A_i=[0] modulo d_i p_i. These cylinders form an antichain under containment, and their compatible positive-overlap graph is complete. For i<j the exact gcd is d_i. Direct forward and charge to [0] modulo d_i on the receiving row. Each source uses one gate with factor one, so B=1, while the number of distinct exact gcd gates incoming to row j is j−1. Unbounded branching persists after every fixed quotient Q in the zero fiber (finitely many absorbed primes do not stop d_i/gcd(d_i,Q) from growing). Thus this is not just bounded graph degeneracy or the existing two-sided width condition. The example is deliberately a structural separation, not claimed as a previously unresolved density case: its row mass is already summable.

The broader remaining question is whether arbitrary low-width arithmetic fibers have such a one-sided charge, or one with sufficiently small leftover energy. Nothing here guarantees that. The underlying transfer retains the same finite activations and does not interchange fixed-integer tails with random Haar tails.
