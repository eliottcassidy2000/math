# Erdős #25: a short chart removes core/private prime separation

This extends [Erdős's arbitrary-crossing-core theorem](https://github.com/eliottcassidy2000/math/blob/60f8184f48d335c3884a97cd16d7ee9749e065b8/research/erdos25-crossing-cores-natural-density-bounded-private-prime-load.md). Preserve its delayed-hit convention: rules on modulus m have at most X/m activated hits through X, and any fixed finite family eventually agrees with its ordinary congruences.

**Theorem.** Suppose distinct moduli admit factorizations m_i=d_i q_i, with each prime dividing at most K of the factors q_i>1, and with Σ_{q_i=1}1/m_i finite. Then the delayed survivors have natural density for arbitrary residues, equal to the Haar survivor measure. There is **no need for any coprimality involving the d_i**, not even gcd(d_i,q_i)=1. In particular it suffices, outside a reciprocal-summable exceptional family, to assign each modulus one of its prime divisors so that any prime is assigned at most K times. An assigned prime may divide arbitrarily many other moduli, and may also divide its own quotient.

## Close the growing chart under all small private factors

Fix a finite prefix F, and let η_F be the Haar probability of avoiding F but being hit by a later ordinary congruence. Then η_F tends to zero. Put D=floor(sqrt(log X)) and fix 0<δ<1/2.

* The active rows with d_i>D and q_i>1 have normalized union cost O(K log log X/D): pick one prime divisor of each q_i, of multiplicity at most K, and upper-bound 1/q_i by that prime's reciprocal.
* The active rows with q_i>X^(1−δ) cost at most K log(1/(1−δ))+o(1). Prime q_i use the reciprocal-prime estimate. Composite q_i have a prime factor <=sqrt(X), so there are at most K sqrt(X) of them, each costing at most X^(-(1−δ)).
* Separately remove the tail rows with q_i=1 by their summable reciprocal bound.
* For the retained rows, place **all** d_i<=D and **all** q_i<=D into the same chart: use P=lcm(1,...,D)^2. Rows with both factors small have their **product** dividing P, regardless of overlap. The entire fixed prefix divides P for large X; the union of small-small tail rows on P-classes avoiding F has normalized count at most η_F+O(P/X), since this union is one periodic event, not one error term per row.
* If q_i>D but it shares a prime with P, that prime is <=D. There are at most K π(D) such rows, so their normalized cost is at most K π(D)/D=o(1). This pays for all spillover from putting *every* small q_i in the chart at once. There is no recursive selection of charts.

The rows left have d_i|P and gcd(q_i,P)=1 automatically, and q_i<=X^(1−δ). Their number is at most K X^(1−δ). Also P<=D^(2D)=X^{o(1)}. In each P-class b avoiding F, their hit count is at most its size or X/P times the sum W_b of 1/q_i for rows whose core matches b, plus O(K X^(1−δ)+1). CRT is now valid without any initial coprimality assumptions. Summing the errors over classes costs o(X). On the Haar side, conditional on b the remaining q_i coordinates lie outside P, and each prime is read at most K times. Read-K Hölder gives hit probability at least 1−exp(−W_b/K), exactly as in the prior proof. Therefore the normalized remaining integer hit bound is at most η_F/(1−exp(−1/K))+o(1).

First let X grow, then δ decrease to zero, then exhaust F. The normalized difference between finite-prefix survivors and actual survivors vanishes. Their densities thus converge to the ordinary Haar survivor measure. The role of delayed activation is to remove all m_i>X and to let each of the discarded row groups be charged by X/m_i.

## Prime-assignment interpretation

On the nonsummable part, bounded-capacity prime assignment of load K is sufficient. In particular, every finite set S of those moduli may be tested by the Hall inequality |S| <= K·|union of their prime divisors|. This finite-family criterion is also sufficient for an infinite assignment: split each right prime into K slots, apply finite Hall to every initial segment, then use König's lemma on the finitely branching tree of assignments (each modulus has finitely many divisor options). Unlike literal private-factor separation, this is a condition on the incidence graph and permits arbitrary crossing or reuse in the quotients. It does not follow automatically for an unrestricted family; the unsummable families failing every bounded-capacity transversal are not covered.
