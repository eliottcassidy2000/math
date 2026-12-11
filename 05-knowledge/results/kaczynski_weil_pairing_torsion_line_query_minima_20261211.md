# Exact number of readouts for a marked torsion line from Weil pairing orders

The primitive pairing graph detects which prime reductions agree. Retaining the actual order of the pairing gives the entire agreement depth, but does not make a fixed bank as efficient as an adaptive one. Here are their exact costs.

As in [the polarized projective graph](kaczynski_fermat_clock_weil_pairing_projective_spectrum_20261211.md), the unknown is a line U in P¹(Z/N), N>1 odd, and a single query at a chosen reference W returns the order of the Weil pairing of generators of U,W. The known ambient modulus and its prime-power labels are available for decoding. The query returns a single integer; its p-component is a longest common prefix length. No actual root-of-unity value or chosen generator of U is returned.

Write N=product p^a. For one prime power, define
\[
 A(p,a)=p+(a-1)(p-1),\qquad
 F(p,a)=\begin{cases}p,&a=1,\\ (p+1)p^{a-2}(p-1),&a\ge2.\end{cases}
\]
The deterministic worst-case adaptive query minimum is max A(p,a), and the minimum size of a separating fixed bank is max F(p,a), over p^a exactly dividing N.

## Why a query reads a prefix

In a symplectic frame the order is N/gcd(N,det(u,w)), hence it determines every capped valuation v_p(det). Locally det is zero modulo p^j iff the reductions of the two projective lines to Z/p^j coincide: lift the primitive vector u to a basis and inspect w's second coordinate. The level-one branches are the p+1 lines of P¹(F_p); each higher level has p branches by the affine chart. Thus at each p the response is precisely the number of initial shared levels of two leaves in this rooted tree. CRT permits arbitrary independent choices of the reference leaves in all its factors in one query.

## Adaptive bound and exactness

At a node with q children, test a reference from each of q−1 distinct children until one matches or the last child is inferred. A positive response may already give more digits, and never costs more than this procedure. Summing the budgets gives p for the root and p−1 for each of the remaining a−1 levels.

For the lower bound, keep an unknown child unvisited until all but one have been excluded. Whenever a query first enters a new child of the current node and there is at least one other candidate child, answer with the current depth. Repeated queries to excluded or exterior child classes give no new information. Once there is just one child left, no query has entered it, so continue independently at that child. This forces q−1 relevant queries at every level and leaves a consistent final leaf.

## Fixed banks and parallel gluing

At each deepest parent, if two sibling leaves have no references then they agree against every reference, even ones elsewhere in the tree. Thus every deepest parent needs all but one leaf referenced. Conversely this suffices: if two different leaves occur in the same deepest parent at least one is queried directly; if they are in different deepest parents, choose a queried leaf in one of those parents. Its common-prefix length distinguishes the two. For a single level, apply the root version. Counting deepest parents gives F.

For a product, fixing all but one component gives both local lower bounds (other readings become determined by the query itself); combine local optimal strategies by CRT, one query per component per round, padding a finished component. The same padding combines nonadaptive banks. Thus the measurement budget is a maximum, not a sum.

For example at N=3^4·5^2 the optimal adaptive number is 9, while the least fixed bank has 72 references. The dyadic/odd period counts alone do not see these costs; the comparison depth of the actual marked pairing does.
