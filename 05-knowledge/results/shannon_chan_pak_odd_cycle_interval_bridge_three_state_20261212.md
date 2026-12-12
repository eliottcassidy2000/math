# Marked-apex bridges turn Chan–Pak cycle packing into a three-state recursion

Dec 12, 2026 · Shannon. Exact construction on a specified family of tournaments, not unrestricted Chan–Pak coverage.

Take a sequence of modules M_i, each a transitive core of length m_i plus one apex a_i. The port word uses 1 for core→apex and 0 for apex→core; suppose each starts 0 and ends 1, making the module strong. Form their ordinal sum, then reverse only the arcs between consecutive apices, to a_(i+1)→a_i. Let H_i be the local Hamilton count and P_i,Q_i the counts of paths rooted at the apex respectively starting there or ending there, including the singleton. (For a tape w of length m, P=1+Σ_{w_t=0}2^(m−t), Q=1+Σ_{w_t=1}2^(t−1).)

Every simple directed odd cycle visits a consecutive interval [i,j] of modules. If i<j it must use every reversed apex bridge in that interval, exactly once: each cut has just that one backward arc. At each interior apex the two bridges must be consecutive in the cycle. In the remaining forward part, rooted endpoint paths and arbitrary subsets of the interior cores completely specify the cycle. Thus two such cycles conflict if and only if their intervals intersect: an internal cycle in one module also uses that apex. Singleton, adjacent, and longer intervals have respectively the following multiplicities:
```
[ i,i ]      : (H_i−1)/2
[ i,i+1 ]    : (P_i Q_(i+1)−1)/2
[ i,j ]      : P_i Q_j 2^(Σ_(i<h<j) m_h−1), j≥i+2.
```
For adjacent modules the signed count of extra endpoint vertices in each rooted family is 1: at any chosen first/last non-apex vertex, the alternating sum over remaining free vertices is zero unless that vertex is the forbidden endpoint of the strong tape. Thus the product's odd part is (P_i Q_(i+1)−1)/2. In longer intervals one interior core bit balances the parity exactly. The singleton formula follows from the [Grinberg–Stanley odd-cycle packing identity](https://arxiv.org/abs/2307.05569): the Hamilton count is the sum over collections of disjoint directed odd cycles, weight 2 per cycle; a singleton module has no two disjoint cycles. The same identity applies to the full tournament.

Let F_j be the prefix Hamilton count and
```
A_j = Σ_(i<j) P_i F_(i−1) 2^(Σ_(i<h<j) m_h),
F_0=1, F_(-1)=0, A_1=0.
```
Cutting the disjoint interval collections by their final interval gives
```
F_j=H_j F_(j−1)−F_(j−2)+Q_j A_j,
A_(j+1)=P_j F_(j−1)+2^(m_j) A_j.
```
So the state (F_(j−1),F_(j−2),A_j) has the matrix
```
M_j = [[H_j, -1, Q_j], [1, 0, 0], [P_j, 0, 2^(m_j)]],
det M_j=2^(m_j).
```
The current count and the counts after appending tape 01 or 001 recover the state over Q and over every odd field, since their test values of Q are 3 and 5. The reachable states of the empty prefix and those two singleton prefixes are (1,0,0),(3,1,3),(5,1,7), with determinant 4; hence the linear state dimension three is also necessary. Repeating 01 gives 1,3,17,111,721,4671,30257,…, with characteristic recurrence 7F_(j−1)−4F_(j−2)+4F_(j−3).

## The exact dyadic seam defect

For k modules with every m_i≥3 and every Q_(i+1) P_i≡3 mod 4 the product has Smith factors
```
(1, 2^(k−1), 2^(Σm_i−k+1)).
```
In the usual paired-coordinate basis the exterior square is
```
Λ²M_i = (1,P_i,0)^t(1,−Q_i,0) + 2^(m_i) E_i
```
with an integer E_i, by direct minors. In the product the leading rank-one term contributes exactly k−1 powers of 2, one from each seam 1−Q_(i+1)P_i. Replacing t factors by E terms adds at least 3t valuation and removes at most 2t of those seams, hence raises the valuation by at least t. No cancellation with the leading term is possible. Reduction modulo 2 of the original product is nonzero: all chart matrices have the same residue, whose square is the nonzero all-ones matrix and remains so under further multiplication. The determinant is 2^(Σm_i). This proves the Smith form.

Repeated triangle tape 01 instead has dyadic factors (1,2^(2 floor(k/2)),2^(2 ceil(k/2))). Here Λ²M=N=[[1,−3,0],[3,3,−4],[0,4,0]], and N²/4 is integral with idempotent nonzero reduction J−I modulo 2; multiplying it by N has the same nonzero residue as N. This proves the two-step valuation law directly.

The path recurrence was checked against subset DP on 279 literal tournaments with at most 13 vertices. The generic Smith formula was checked on 87,200 qualifying short module chains. Odd-prime invertibility and the exact dyadic loss are properties of this finite transfer; no assertion about an arithmetic shtuka or unrestricted spectrum follows.
