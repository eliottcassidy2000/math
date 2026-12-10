# Unpinning edge guards reverses the pinned totient graph objective

**PROVED** on a partially conditioned face; no assertion about the global minimum or a solution of Carmichael. In a controlled version of the [arbitrary conflict-graph construction](cauchy_totient_support_switches_20261210/README.md), allowing just the edge guards to leave turns unit-cost additions into rewards proportional to the covered edge weights.

Let $G=(V,E)$ be a finite simple graph. Choose distinct odd primes $q_e>3$ for the edges so that no $q_e$ divides another $q_f-1$. This can be done inductively by making each new prime larger than the old ones and congruent to 2 modulo each old prime; one may also require $q_e=3\bmod4$. Let $W$ be the set of odd prime divisors of all $q_e-1$; it is disjoint from the edge-prime set $Q_E$.

Choose optional primes $p_i$ as in the pinned graph construction, with one extra CRT condition: require $p_i=1\bmod p$ for all $p\in W$. More explicitly, prescribe $p_i=3\bmod4$ and use residue $1+q_e$ modulo $q_e^2$ at incident edges, residue 2 at nonincident edges. Choose the $p_i$ in increasing order above $W\cup Q_E$ and use residue 2 modulo all earlier optional primes. All required residues are units and the moduli are pairwise coprime, so Dirichlet's theorem on primes in arithmetic progressions supplies the primes. Let $Q$ be the union of the odd prime divisors of $p_i-1$. Then $W\cup Q_E\subseteq Q$, and $Q$ is disjoint from the optional primes.

For each odd row $p$ put $B_p=\sum_{q\in Q}v_p(q-1)$. Use target odd valuations $B_{q_e}+1$ on edge rows, $B_p+\sum_i v_p(p_i-1)$ on other rows of $Q$, and $B_p$ on rows outside $Q$. Pin $Q\setminus Q_E$ in and all primes outside $Q\cup\{p_i\}$ out, but **do not pin** $Q_E$.

## Exact partially pinned fibre

For a selected optional set $I\subseteq V$, let $E(I)$ be the edges incident to at least one selected vertex. The possibilities are exactly:

1. $I$ is independent.
2. The edge guard $q_e$ is required if $e\notin E(I)$.
3. The edge guard $q_e$ is free if $e\in E(I)$.

In fact deleting an edge guard changes no debit at any edge row, by the antichain condition. The edge row therefore sees exactly $B_{q_e}$ plus the number of selected endpoints before restoring its own exponent. Its capacity is $B_{q_e}+1$. Two selected endpoints are impossible, zero requires the absorber, and one allows either choice. Outside the edge rows any freed odd debit lands in $W$, which is pinned in, and other positive additions were already budgeted. In rows outside $Q$ neither a deletion nor an optional insertion changes any debit. Thus these tests are sufficient by reconstructing the exponents from the valuation ledger.

Write $c(q)=v_2(q-1)$ and $c_0=\sum_{q\in Q\setminus Q_E}c(q)$. The exact support-cost polynomial is
$$
z^{c_0}\sum_{I\text{ independent}} z^{|I|}
\prod_{e\notin E(I)}z^{c(q_e)}
\prod_{e\in E(I)}(1+z^{c(q_e)}).
$$
At fixed $I$ the cheapest support drops all hit guards. Its change from the fully pinned empty-optional support is $|I|-\sum_{e\in E(I)}c(q_e)$. For independent $I$, no edge is counted twice, so minimizing is exactly the weighted independent-set problem with vertex profit $\sum_{e\ni i} c(q_e)-1$. With cost-one edge guards this is degree minus one. In particular any vertex of degree at least two supplies a **strictly cheaper** odd preimage than the unique minimum of the original fully pinned face. This follows without searching for any external prime.

## Three-vertex exact replay

Use the path with edge guards 7 and 13, pinned guard 3, and optional primes $43,547,79$ in path order. The odd predecessors are $21,273,39$, respectively; every optional cost is one. The odd target is $3^5\cdot7\cdot13=22113$. With all guards pinned, the cheapest odd preimage is $3^4\cdot7^2\cdot13^2=670761$ of cost 4. Inserting the center and dropping both edge guards gives $3^5\cdot547=132921$ of cost 2 on the same odd ray. The totients are 353808 and 88452 respectively, confirming the costs. Trial division through 23 checks the largest optional prime.

The typed connection to the [connected-exchange count](riemann_carmichael_connected_exchange_gas_20261210.md) is the choice of reference support: around a true unique minimum, each feasible connected exchange has positive grade. Here the center and its two removed guards form a connected exchange of grade $-2$ around a *pinned* minimum. Thus a conflict graph can describe the face exactly while saying nothing about exposure by absolute totient cost. The uncontrolled step remains the primes outside this enlarged face.
