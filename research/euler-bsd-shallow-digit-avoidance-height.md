# A shallow-digit height bound for avoiding common-chart collisions

The [joint formal ladder](https://github.com/eliottcassidy2000/math/blob/d7392dc148807ecab7fe0a325c4dd10a73b7a604/research/bsd-marked-reduction-joint-formal-ladders.md) decides reachability at arbitrary depths. For avoidance one does not have to pay for the full depth. Here is an elementary height certificate along any one cyclic direction in a fixed joint first-residue fibre.

Fix finitely many distinct odd good primes and one representative V of a reachable joint first-residue class of shifts. Let U be an infinite-order rational point in the kernel of all these first reductions (the shifts V and U can be chosen in the same subgroup H as in the ladder). For example, multiply any infinite-order element by the lcm of its reduced orders. On the line V+tU with t an integer, write h_p=v_p(log_p U). For each p let T_p be a set of at most B_p positive-depth targets to avoid modulo p^(k_p) in this first-residue class; discard targets not on the image of the line. For common-chart failure the targets are the **intersection** of the two named mark sets, so B_p can be at most D, not D². In the following replace B_p by the actual number of surviving targets if it is smaller.

The kernel of the map t to the p-th residue at depth k_p is p^(a_p)Z, a_p=max(0,k_p−h_p), by the good odd prime formal logarithm. Each surviving target therefore forbids one residue class of t mod p^(a_p). If a_p=0, the entire line is forbidden or no target survives. If all classes mod p^(a_p) are forbidden at any prime, avoidance on this line is impossible. In all other cases there is a single residue class modulo p^(b_p) disjoint from all forbidden classes, with
```
b_p = min(a_p, ceil(log_p(B_p+1))).
```
For b_p=a_p this follows by not being fully covered. Otherwise p^(b_p)>B_p, so the projections of the forbidden classes omit a residue. Thus deep carries can be excluded by reading only the first few *available* digits, regardless of the maximum target depth.

## Height without paying the product of large primes

Ignore primes with no surviving target. Put B=sum B_p. At the primes p≤B choose the shallow safe class just proved and combine them into t≡t₀ mod M, where M=∏_(p≤B) p^(b_p); use t₀=0, M=1 for an empty product. Among the B+1 consecutive progression members centered as closely as possible at zero, each target at a remaining prime p>B eliminates at most one member: M is coprime to p, and the indices in the progression differ by at most B. Together those targets ban at most B members. Consequently some successful t satisfies |t|≤(B+1)M/2. In particular when every selected prime exceeds B, there is a successful |t|≤ceil(B/2), regardless of the requested depths or prime sizes.

For the standard [Néron–Tate positive semidefinite pairing](https://web.math.princeton.edu/~shouwu/teaching/RatP.pdf), the resulting bound is
```
sqrt(hat h(V+tU)) ≤ sqrt(hat h(V)) + ((B+1)M/2) sqrt(hat h(U)).
```
It bounds the chosen rational shift, in terms of the costs of the initial residue representative and common kernel direction. It does not bound a global section family or produce an inexpensive U. For the chart application take t outside the indicated common-collision targets at the first depth one needs to avoid. This is a local repacking argument, not a replacement for the manuscript's global height step.

The count distinction is the same as the older marked staircase idea: if only a crossing must be avoided, resolving a complete address is stronger than necessary. Project the forbidden marked cells to the shortest prefix that leaves a spare cell. Large moduli need not be paid for at all: on a short progression one target can hit at most one candidate. This is usable for exact residue fences; it does not turn a synthetic Gilbreath fence into a constraint on genuine consecutive primes.
