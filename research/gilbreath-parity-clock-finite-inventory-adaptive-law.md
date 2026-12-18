# The finite-inventory singleton law explains the missing Gilbreath clock read

In [Hardy's width-35 clock](https://github.com/eliottcassidy2000/math/blob/e70a713ed7d51adc3162e45c1e30971e5cc49d7d/research/hardy-gilbreath-width35-guarded-product-parity-clock-code.md), one product fiber contains three candidates, and any nonconstant phase singles out one candidate after a known complement. There are finitely many phases of each type and no rereads. The clock's exact adaptive budgets follow from an inventory invariant, not a minimax search.

## Theorem

There are k≥2 candidates. Every useful available read isolates exactly one candidate (the other reply identifies its complement). Query type i has c_i distinct fresh copies; candidate i has remaining lie allowance r_i≥0. At most e flagged erasures remain. An erased query consumes its physical copy. Define s=e+1 and u_i=c_i−r_i. A successful protocol exists iff
```
c_i+c_j ≥ r_i+r_j+e+1 for every pair i≠j.
```
When feasible, its optimal worst-case number of adaptive reads is
```
sum_i r_i + e + k−1.
```
The fixed optimum is
```
sum_i r_i + max(floor(s/2)+(k−1)ceil(s/2), (k−1)s−(k−2)min_i u_i).
```
The same adaptive optimum holds if the queries arrive in an arbitrary fixed chronological order and must be used or skipped on arrival.

## Pairwise reserve is the only state invariant needed for feasibility

The pair (i,j) differs exactly on copies of types i,j. For necessity, return the common answer on all other reads and erase or split the answers of the first r_i+r_j+e separating opportunities, spending no more than each remaining allowance. That keeps both possible through the entire stock if the inequality fails.

For sufficiency, whenever a read separates a still-live pair, using it lowers the pair's available distance by one and lowers the needed distance by one: either an erasure is spent or exactly one candidate spends a lie. When a read does not separate a pair, its available distance does not change and its needed distance cannot increase. Thus the pair inequalities are forward invariant. Discarding a query constant on all live candidates has no effect on any live pair. So one can simply take **every useful arriving query**, even in a fixed chronological order, and stop as soon as only one candidate survives.

Charge one unit per useful query against the potential sum of live allowances plus erasure budget plus number of live candidates minus one. On a nonerasure at least one candidate spends a unit of allowance or leaves the live set. On an erasure a unit of the erasure budget goes away. The potential pays for every read. For the matching lower bound, return erasures on useful reads first, then give the majority bit as long as at least three candidates survive. The majority answer charges exactly one allowance or eliminates one candidate if its allowance was zero. Uninformative reads cannot help. At two candidates, splitting answers on their disagreements forces exactly the sum of the remaining allowances plus one more useful read. This extends the archive's [unrestricted majority adversary](https://github.com/eliottcassidy2000/abstract-structures/blob/e9cbda94c6404d151fabcebe6a284b19b7f700da/abstract-concepts/triangle-majority-adversary-asymmetric-bit-budgets.md) to finite inventories and chronological access.

For fixed reads write x_i for type counts and y_i=x_i−r_i. Then y_i+y_j≥s and −r_i≤y_i≤u_i. If the smallest available u is below floor(s/2), take it and put all other y equal to s−u; pairwise feasibility supplies the required stock. This is optimal since the sum is at least (k−1)s−(k−2)u. Otherwise take floor(s/2) for one type and ceil(s/2) for all others. Feasibility implies there cannot be two types short of ceil(s/2), so put the floor at the possible short type. This is optimal because if the least chosen y is ≤floor(s/2), the other k−1 coordinates are all at least s−y; if it is ≥ceil(s/2) the claimed lower bound is immediate.

## Width 35 and genuine deadlines

For stocks (10,6,3) and equal lie budgets t, feasibility ends at t=4 for zero erasures. The adaptive formula is 3t+2. The fixed formula is max(3t+2,4t−1). At four lies the saving is exactly one physical read, even with a chronological deadline.

For deadline h use as c_i just the copies arriving by h. The first h where min_(i<j)(c_i+c_j) reaches 2t+e+1 is the **exact earliest possible worst-case deadline**, fixed or adaptive. The associated adaptive minimum number of reads is attained within that earliest deadline using the forward-invariant rule. For t=0,1,2,3,4 with e=0, Hardy's phase lists give h=5,7,9,18,26. At t=4, a 14-read adaptive worst-case protocol completes by append 26, without passing to a second period; 15 fixed reads suffice within the same window. For t≥5 even the entire one-period bank cannot work. These are prepared parity readouts with matched append parities, not control over actual future prime gaps or a proof about their unsigned magnitudes.
