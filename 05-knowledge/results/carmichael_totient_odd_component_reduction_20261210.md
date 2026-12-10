# A smallest Carmichael counterexample has a connected odd-prime incidence graph

This strengthens the [first-cost-gap reformulation](carmichael_totient_first_cost_gap_20261210.md). It makes the exact local budgets into independent components except for the one shared cost. It does not prove that the resulting connected case is impossible.

## The bounded candidate graph

Fix the odd part u of a totient and a cost cap K. For an odd prime q put

    e(q)=v₂(q−1),            d(q)=(q−1)/2^e(q).

Every prime in an odd solution m with odd part of φ(m) equal to u and v₂(φ(m))≤K is a candidate q=1+2^j d where 1≤j≤K and d|u. Conversely this lists every candidate satisfying exactly those two necessary conditions. The candidate set is finite. On the prime divisors of u, make a hyperedge for each candidate q consisting of the prime divisors of d(q), together with q itself if q|u. Empty hyperedges are allowed: a Fermat prime absent from u only spends cost. A prime divisor of u with no edges remains a singleton.

For a selected support T, at each odd prime p the remaining valuation after paying the predecessor products is

    R_p = v_p(u) − Σ_{q∈T} v_p(d(q)).

One must have R_p≥0 for p∈T, and R_p=0 otherwise. On T the exponent in m is 1+R_p; a selected q outside the primes of u thus occurs only to exponent one. The cost is Σ_{q∈T} e(q). Each nonempty hyperedge belongs to one component, so all odd-prime tests factor by component. Only the sum of costs couples the choices.

For each component form the polynomial counting admissible local supports by cost, truncated after degree K. Include a separate factor (1+z^{e(q)}) for every empty-hyperedge candidate. Multiply and truncate at degree K; the coefficient of z^j is exactly b_j(u) from the first-gap reformulation. Proof: odd feasibility and exponents are determined row by row, independent across the hypergraph components; the product convolves the cost. In particular, minimum costs add and minimum multiplicities multiply. If the minimum is unique, the first extra cost is the smallest local gap (when it lies within the cap). An unchanged component can always be set to its local minimum, so no choice combining several strictly more expensive components can beat the cheapest such individual change.

Example u=123=3·41, K=3. There is no linking candidate: 2^j·123+1 is composite for j=1,2,3; q=3 only touches 3, and q=41 has odd predecessor 5, which is ineligible. The 3-component candidates are 3,7,13, giving local polynomial 2z+2z²+z³. The 41-component consists of q=83 and contributes z. The remaining candidate 5 is an independent (1+z²); thus b₂=2 and b₃=2, the odd solutions at those costs being (581,747) and (1079,1743). Trial division verifies each candidate and exclusion.

## Anchor reduction for a bad ray

Suppose the ray u violates the first-gap property. Then u is divisible by 3, since otherwise q=3 would be an optional empty-edge candidate of cost one. Let m be its unique minimum-cost odd solution, of cost a₀. Build the graph with K=a₀+1, and let C be the component containing prime 3. Put u_C=∏_{p∈C}p^{v_p(u)} and let m_C retain exactly those prime powers of m whose candidate hyperedges are in C. No empty-edge prime can be in a minimum since dropping it leaves odd feasibility unchanged and lowers the cost.

**Claim.** The ray u_C is also bad, with unique minimum m_C. Suppose an alternative odd solution on u_C had cost at most c(m_C)+1. Its primes are in the original bounded candidate list, since its odd target divides u and its cost is at most K. Any prime with nonempty original hyperedge but no permitted odd debit inside C would have to be a Fermat prime lying in u outside C: indeed d(q)|u_C, and if d(q)>1 the edge connects into C. Such a Fermat prime becomes an empty-edge option for u_C and costs at least two, since 3 belongs to C. The same holds for any original empty-edge option (again it cannot be 3). The choices whose original footprint is in C obey exactly the original local equations, so they already cost at least c(m_C); hence no such additional cost-two prime can be selected within c(m_C)+1. Now lift the alternative by keeping every other component of m. Its cost is at most a₀+1 and it differs from m, contradiction. This rules out both a cheaper solution and a second solution at the allowed gap.

If any prime of u lies outside C, the local odd part for that other component is >1, so m_C<m. The resulting counterexample 4m_C is smaller than 4m. Hence for a smallest counterexample n to Carmichael, n=4m and the candidate graph at K=v₂(φ(n)) is connected on the odd prime divisors of φ(n). All vertices must connect through predecessor incidences available within the exact cost budget, not merely through a path in the unrestricted prime graph.

The seminar's [Euclidean matching forest](https://app.slack.com/archives/C0CR5PHT4LR/p1796891472077649) and [component dynamic program](https://app.slack.com/archives/C0CR5PHT4LR/p1796891472468249) suggested splitting the finite configuration space before optimizing its cost. The anchor check is needed here because projecting to a component changes which Fermat primes are empty edges. The next substantive step is to prove a uniform first-gap move in the connected component containing 3, or locate a structural obstruction to common proposed moves.
