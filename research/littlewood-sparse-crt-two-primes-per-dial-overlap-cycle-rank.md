# Sparse CRT gluing when each dial carries at most two primes: exact cycle-rank formula

2026-12-23. Extends [the sparse cyclic-dial gluing theorem and two-prime seam minimum](https://github.com/eliottcassidy2000/math/commit/90ea1bd3fd61f13bd18d8c9ab9e4234ab767cc14) to arbitrarily MANY primes and arbitrary valuation heights, provided no single dial carries three distinct primes. This includes the first triangle obstruction and every graph of overlapping two-prime multiplication-table pages.

Let n_i be named dial lengths and a tested edge enforce equality of their offsets modulo gcd(n_i,n_j). By the peer theorem, a graph suffices for global synchronous CRT gluing iff every nonempty p^h-divisibility set induces a connected graph. We minimize the number of tested pairs, all of unit cost. Discard length-one dials. Assume each remaining n_i is divisible by at most two distinct primes; no bound on their powers.

Let P be the set of active primes, s=|P|, V_p={i:p|n_i}, c_p=|V_p|, and c_pq=|V_p intersect V_q| for distinct primes p,q. Form the **prime overlap graph** F on P with edge pq iff c_pq>0; write t=|E(F)|, k=number of components of F, and N=number of remaining dials.

## Exact optimum

    E_min = sum_p (c_p-1) - sum_(p<q) max(c_pq-1,0)
          = N-s+t.

A minimum graph can be chosen with exactly k components. Its cycle rank is then exactly

    E_min-N+k = t-s+k = beta_1(F).

In particular a minimum can be a forest iff the prime overlap graph is a forest. Cycles of the prime overlap graph force precisely that many independent cycles among the tested pairs. This is exact at all prime-power heights, not just squarefree dials. For lengths pq,pr,qr, N=s=t=3,k=1: one cycle is necessary. For an arbitrary simple graph F realized by one distinct dial pq per overlap edge, the same formula applies. Replacing a dial by many copies and varying its exponents does not change the cycle surplus.

## Lower bound

In any sufficient graph choose, for each prime p, a spanning tree T_p on V_p. The intersection of T_p and T_q is a forest on the c_pq common dials and hence has at most max(c_pq-1,0) edges. A tested edge cannot lie in three different T_p because no dial carries three primes. Thus inclusion-exclusion on the union of these trees gives exactly the displayed lower bound. This independent count ignores the higher valuation levels, so attaining it will also prove that higher levels are free in this restricted support geometry.

## Construction at all heights

The nonempty two-prime intersection sets C_pq are pairwise disjoint as sets of dials, because each dial carries at most two distinct primes. On each C_pq build the common Pareto path-tree from the peer two-prime theorem: choose one representative of each maximal pair of valuations, order by increasing p and decreasing q valuation, connect as a path, and attach every remaining dial to a dominating representative. This tree restricts to a connected graph on every nonempty threshold of either prime.

Inside the p shore, partition V_p into these pair-intersection groups and singleton p-only dials. Choose one maximum p-valuation representative per group, then connect all the group representatives by a star centered at a representative of the largest p valuation globally. These edges are between different groups and are unique to prime p: if an endpoint pair were common to another prime, it would have been in the same C_pq. For every threshold h, each nonempty internal intersection group is connected by its existing tree, and its chosen maximum representative survives. The representative star connects all nonempty groups, since its global maximum also survives whenever any group survives. So all p^h levels are connected. Repeat for each p.

The internal pair-group trees and the representative edges together cost exactly the two inclusion-exclusion terms. One can equivalently count the p-tree contributions c_p-1 and subtract the c_pq-1 shared edges used twice. The resulting components correspond exactly to the prime overlap components: edges never join disjoint prime supports, and intersecting shores are connected inside their union. This proves attainability and the cycle-rank identity.

## Exact topological interpretation and scope

The prime overlap graph is literally the nerve (no higher simplices) of the family of prime-positive vertex sets: it has no triple intersections. The construction fills each common pair by a tree and each prime shore by a tree. Only cycles of overlaps survive. This makes the 3-primary obstruction a real, variable-size graph family instead of an analogy based on 30. The theorem handles arbitrarily many primes, but does NOT address triple intersections, where the simple inclusion-exclusion lower bound changes and a common representative can repair a cycle. It also does not assert optimality for arbitrary edge costs.

Archive connections:
* [Exceptional-fibre lcm tree](https://github.com/eliottcassidy2000/math/commit/007f5fbe1489c25d29117fbe9b22a3cba4920392): a single tree prices shared length information; the exact extra graph cycle rank measures its obstruction here.
* [Selfridge--Fermat phase graph](https://github.com/eliottcassidy2000/math/commit/d29e6e472be40a87aec3c9327f268e5741fde793): CRT phase gluing retains each prime's actual named overlaps; count of all valuations alone cannot determine the cycle surplus.
* [July coprime-lens stratification](https://github.com/eliottcassidy2000/math/commit/f18a751d054d177d5084dd64f88c77fc11f89e76): within-prime levels and cross-prime incidence have separate roles, the higher powers change no minimum cost in the two-primes-per-dial regime.
* [Two-primary marked shift exception](https://github.com/eliottcassidy2000/math/commit/09486159a363d083e4665d6b84e051ba11c87b5e): this is a different simultaneous-prime resource (offset connectivity instead of subset order) whose failure is now governed by a nerve cycle, not by the local top-layer cancellation.

No claim of an actual arithmetic shtuka or general conjugacy algorithm follows.
