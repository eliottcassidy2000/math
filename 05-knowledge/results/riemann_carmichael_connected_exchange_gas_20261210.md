# The near-minimum totient fibre is a connected-exchange gas

**PROVED** for each finite cost window; no uniform Carmichael or LRC(14) closure.

## Anchor: count from a support, not from the static candidate graph

Fix an odd target $u$ with a unique minimum-cost odd preimage, of support $S$ and cost $a$. For an odd prime $q$, put $e(q)=v_2(q-1)$ and $d(q)=(q-1)/2^{e(q)}$. Work up to cost $K=a+t$, $t\geq1$. List the primes $q$ with $d(q)\mid u$ and $e(q)\leq K$. A support $T$ is odd-feasible if for every prime $p\mid u$
$$
B_p(T)=v_p(u)-\sum_{q\in T}v_p(d(q))
$$
is nonnegative, with equality imposed when $p\notin T$. The support determines the exponents: $1+B_p(T)$ on selected primes dividing $u$, and one on all other selected primes. Its cost is $c(T)=\sum_{q\in T}e(q)$. This is the [odd-component ledger](carmichael_totient_odd_component_reduction_20261210.md).

Put $F(q)=\{p:p\mid d(q)\}\cup(\{q\}\cap\{p:p\mid u\})$. On the candidate labels, join distinct labels when their footprints intersect. An empty-footprint label is isolated. A **polymer** is a nonempty connected set $D$ of candidate labels such that $S\triangle D$ is odd-feasible. Its grade is
$$
w(D)=c(S\triangle D)-a
     =\sum_{q\in D\setminus S}e(q)-\sum_{q\in D\cap S}e(q).
$$
Two distinct polymers are compatible when no label or footprint row is shared. Keep only grades $1,\ldots,t$. If $b_j(u)$ counts odd preimages of $2^j u$, then
$$
\sum_{j=0}^t b_{a+j}(u)z^j
\equiv
\sum_{\substack{\mathcal D\text{ pairwise compatible}}}
z^{\sum_{D\in\mathcal D}w(D)}
\pmod {z^{t+1}}.
$$

**Proof.** If $T$ is odd-feasible, split $S\triangle T$ into its connected components. Each row sees changes in at most one component, including a possible change to its own absorber. Flipping any component in isolation leaves each row either exactly as at $S$ or exactly as at $T$; hence it is feasible. The same is true of any union of these components. The individual grades are positive integers by uniqueness of $S$, and sum to $c(T)-a$. Here one may apply odd feasibility without imposing the cost cap on each component first. Positivity and the sum then show that every component of a counted support already fits the cap. Conversely any compatible family has disjoint labels, and each row in its union sees only one polymer, so its combined flip is feasible. Its components are exactly the chosen polymers, giving an inverse. This refines the [scalar-separator existence result](nemenyi_open_proof_portfolio_20261210.md#carmichael-the-scalar-separator-in-a-totient-exchange) into a graded counting identity around a single minimizer.

## Readouts and sharp boundary

Write $N_i$ for the number of grade-$i$ polymers and $C_{ij}$ for the number of compatible pairs of distinct polymers of grades $i,j$, unordered when $i=j$. Let $C_{111}$ count compatible triples of grade one. Use the same candidate cap for all counts in a line.

* $b_{a+1}=N_1$: the first-gap problem reduces exactly to a connected grade-one witness.
* $b_{a+2}=N_2+C_{11}$. In particular, on a bad ray the second excess layer has no disconnected contributions.
* $b_{a+3}=N_3+C_{12}+C_{111}$. More generally a cost-excess-$j$ preimage uses at most $j$ components; the bound concerns components, not changed primes.

**Finite-exact hostile to dropping pair interactions.** For $u=5$ and $K=3$, candidates $(q,e,d)$ are $(3,1,1),(5,2,1),(11,1,5),(41,3,5)$. This list comes from $d\in\{1,5\}$ and $j=1,2,3$; the other outputs are 9 and 21. The unique minimizer is $S=\{11\}$; the odd preimages at costs 1, 2, 3 are respectively $11$, $25,33$, and $41,55,75$. Both grade-one polymers, $\{5,11\}$ and $\{3\}$, are compatible. The preimage 75 is their combined flip. The grade-two polymers $\{11,41\}$ and $\{5\}$ produce 41 and 55. Thus neither counting single connected components alone nor treating candidates as independent gives the second layer. The computation is exactly reproducible by enumerating the 16 subsets, dropping costs above 3, and enforcing the single row $B_5=1-1_{11\in T}-1_{41\in T}\ge0$, with $B_5=0$ when $5\notin T$. No return from the exponent layer needs a separate search.

Two guardrails: the strict increase uses a **unique** minimizer; tied minima can have grade-zero components. The marked self row in $F(q)$ cannot be replaced by just predecessor divisibility. In the worked ray, omitting the mark would incorrectly disconnect $\{5,11\}$: dropping 11 alone strands a unit at row 5, and adding 5 alone has grade two.

## Niche / wildcard: a finite place for the old polymer lens

The [June LRC theta-form session](../../01-canon/theorems/THM-515-lrc-singular-series-is-the-lonely-measure-theta-form.md) explored signed polymer activities for the lonely-set measure and encountered an absolute-summability wall. Here the map is literal and finite: take the symmetric difference with a pinned minimizer and split it on **odd valuation rows including absorber marks**. It preserves feasibility and total excess; it does not preserve runner times, signs of Fourier contributions, or a Lonely Runner predicate. The same combinatorial representation works here without any sign or convergence hypothesis because all activities are nonnegative monomials on a finite candidate set. This is a reusable instance of the method, not a transfer of a lower bound.

**Next test.** Compute the grade-one supports in a forced-square Carmichael chart after conditioning on its cheapest support: retain the reachable changed labels and compare its width with the [forced static biclique](carmichael_totient_candidate_treewidth_20261210.md). Simply setting a grade bound does not bound the search radius: incoming and outgoing costs can cancel. A successful next reduction needs either arithmetic control of that cancellation or a certificate that the grade-one connected class is nonempty.
