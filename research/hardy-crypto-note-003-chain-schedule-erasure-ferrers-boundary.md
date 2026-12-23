# Cyclic 38/223 — 000003: exact erasure budget of a chain schedule
Source: [pinned opening overview](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000003-fast-mlkem-mldsa/README.md). Motivated by independent scheduling constraints only. No cryptographic implementation, optimization or attack method is developed.

## Model and exact theorem
There are n independent chains of a_i tasks, m ordered rounds with capacities b_j, and at most one task of a given chain in any round. All chain/round pairs initially allowed. An erasure forbids one such pair, not an entire round. Sort demands decreasingly and capacities increasingly; let A_k and B_t denote their prefix sums, with B_0=0. Assume some task exists. The fewest erasures sufficient to make a feasible instance infeasible is exactly
    E = min_{1<=k<=n, 0<=t<=m, B_t<A_k} [k(m-t)+B_t-A_k+1].
For an already infeasible instance the corresponding answer is max(0,E), interpreted as zero. Thus the robust scheduling problem is a two-dimensional Ferrers boundary, not a search over all masks.

Proof: place a unit-capacity edge from each chain to each round, source capacities a_i, sink capacities b_j. Each integral full flow assigns a chain's tasks to selected rounds in their natural temporal order. A cut with k chains and t rounds on the source side needs at least A(S) capacity from its outgoing chain-round edges and selected round capacities. Deleting edges can make that cut insufficient iff B(T)<A(S). Its exact deletion cost is k(m-t)+B(T)-A(S)+1 (positive for a feasible instance), attained by deleting that many crossing edges. This number does not exceed their count because B(T)<A(S). At fixed k,t minimize by taking the largest demands and smallest capacities; this also preserves eligibility. Minimize over k,t. Feasibility without erasures is equivalently A_k<=sum_j min(k,b_j) for all k, the capacity version of Gale–Ryser.

For constant b_j=p>0 and feasible input, the t-minimizer is zero when k<=p, otherwise floor((A_k-1)/p), so the formula reduces to n terms:
    E=min_{k:A_k>0} [km-A_k+1-(k-p)_+ floor((A_k-1)/p)].
For n=17, m=17, p=8, all lengths 8, this gives E=10 (not a cryptographic threshold guarantee; this is an abstract chain system).

## Replay
Enumerate n,m=1..3, all demands 0..m and round capacities 0..n, excluding all-zero demand. Compute direct 0-1 schedule feasibility for every allowed-edge board by enumerating schedule masks and upward closure. Compare minimum forbidden-cell count with the formula, including infeasible instances. 4,996 models and 2,118,568 board checks, no discrepancies.

## Bridges
- [Staircase RSK paradox](https://github.com/eliottcassidy2000/math/blob/a41180eb1046f427c5fa4f15d00417cdd1e3a53a/04-computation/staircase_rsk_paradox_s164d.py): prefix shapes and conjugation encode the exact capacity region.
- [Dyadic sandwich Ferrers divisor ladder](https://github.com/eliottcassidy2000/math/blob/a41180eb1046f427c5fa4f15d00417cdd1e3a53a/research/riemann-dyadic-sandwich-ferrers-divisor-ladder.md): nested rectangles separate slope/length constraints from total mass.
- [Degree-resolved cross-shell Hall](https://github.com/eliottcassidy2000/math/blob/a41180eb1046f427c5fa4f15d00417cdd1e3a53a/04-computation/amm12592_degree_resolved_hall_thm3024.py): exact extremal cut reduction, now with named absent cells.
Compare Kaczynski's regular tournament completion: his cyclic interval construction balances residual degrees; here even arbitrary deletions have a precise universal certificate. No open problem or source implementation is claimed solved.
