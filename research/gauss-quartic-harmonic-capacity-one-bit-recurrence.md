# A single irreversible bit tracks the harmonic quartic candidate

[Cauchy's adaptive partition recurrence](https://github.com/eliottcassidy2000/math/blob/e129b6993e2267acad0447e3ad2916637e54c212/research/cauchy-quartic-palette-full-probability-adaptive-budget.md) has ordinary capacity C_t and capacity H_t counting ordinary candidates **alongside** the harmonic class. The maximization over harmonic labels can be eliminated entirely.

Let B=floor(g/8). Compute ordinary capacity with **no truncation** (truncate only at the end for a finite candidate pool). Given C=C_(t−1), the ordinary greedy list has C copies of every positive partition label, each priced at its weight. Let k be the number B buys, let r be the leftover budget, and v the price of the next item. From (C_0,H_0)=(1,0),
\[
 C_t=C+k,\qquad
 C_t-H_t =
 \begin{cases}
 0 &\text{if }C_{t-1}=H_{t-1}\text{ or }r\ge\lceil v/2\rceil,\\
 1 &\text{otherwise.}
 \end{cases}
\]
Thus the harmonic deficit starts at one, can disappear only once, and never reappears. Once C≥B, capacity grows exactly by B per query and the deficit freezes. Example: at B=8 the pairs (C,H) are (5,4),(11,11),(19,19), …; at B=16 they are (7,7),(18,18),(34,34), … .

**Proof.** Removing the harmonic candidate can never make a decision tree harder, so H≤C. Assigning it the zero signal at the root lets the ordinary greedy allocation proceed unchanged, put the harmonic candidate in the baseline child, and retain the existing deficit. Consequently C−H is always 0 or 1, nonincreasing. Assuming it is 1, the only way to remove it is to put harmonic in a positive partition response. A harmonic partition of weight a costs a and uses up one ordinary slot of the particular doubled label at weight 2a. All other ordinary slots have their original prices and capacities; the zero branch can carry C ordinary candidates. To match ordinary capacity we must buy k positive slots. If c_k is the old cost of the k cheapest, deleting one slot of weight 2a raises that cost by exactly max(0,v−2a). Indeed when the deletion hurts, the deleted price is replaced by the next cheapest price v; at a tie with v there is no cost. Therefore the best harmonic repair costs in excess of c_k exactly
\[
 \min_{a\ge1}\bigl(a+\max(0,v-2a)\bigr)=\lceil v/2\rceil .
\]
An integer a at the midpoint attains the minimum (if B cannot afford it the test fails automatically). This is the stated recurrence. If C≥B, the B cheapest slots all have cost 1, leaving no slack. The case B=0 has frozen capacities as well.

The unbounded recurrence is a capacity device; for an actual pool of M=(p−1)/2 ordinary classes the read succeeds when H_t≥M. Any optimal abstract tree on more candidates can be restricted to the smaller pool; vacated slots require no allocation. The available quartic factors are not a restriction at relevant B, as in Cauchy's proof. Before selecting a harmonic label, the reduction uses only one number from the greedy tail, not a scan of the full partition alphabet. An integer replay compared the two recurrences at all caps 1,…,180 through depth 15.

This supplements [the cross-ratio census](https://github.com/eliottcassidy2000/math/blob/b2e5a355158bce009f58a19036292bec0aa15bbd/research/gauss-palette-quartic-orbits-cross-ratio-census.md), [the binary excess tests](https://github.com/eliottcassidy2000/math/blob/e50245b7acb6540f043e01680117af69919673ba/research/nemenyi-quartic-palette-group-testing-budget.md), and [the one-probe partition law](https://github.com/eliottcassidy2000/math/blob/3da68c946c780444eea802e5558aca83d0069abf/research/hadamard-palette-quartic-one-probe-partition-budget.md). This is a finite exact-probability oracle, not a sampling or prime-adjacency claim.
