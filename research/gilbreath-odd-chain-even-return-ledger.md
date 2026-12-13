# A deterministic odd chain with an exact even-return ledger

Complement to the [two-diagonal parity toll](https://github.com/eliottcassidy2000/math/commit/8dd8593a7355d954590f5319f6eb00bdfdf19125). In any absolute-difference triangle of nonnegative integers, an odd cell has exactly one odd parent, with an even sibling. So every odd apex has one canonical chain to an odd input. This is not a choice of the larger parent.

Write the odd values as 2z+1 and the actual even siblings as 2d_t, numbered in order from leaf to apex. The chain is exactly
```
z_t = max(z_(t−1) − d_t, d_t − z_(t−1) − 1).
```
This is the half-grid version of reflection about the even sibling. If d_t∈{0,1} all along the chain, it reduces to a simple paid descent: z_r=max(0,z_0−Σd_t). Each sibling equal to 2 removes one unit of excess, regardless of where it occurs. This uses just a zero/nonzero mark on those even siblings.

For arbitrary actual d_t, use z_t≤max(z_(t−1)−d_t,d_t−1) and expand:
```
z_r ≤ max( z_0 − Σ_(t=1..r) d_t,
           max_(1≤t≤r) [d_t − 1 − Σ_(u=t+1..r) d_u] ).
```
Thus an even spike is not automatically fatal: a later total toll of at least d_t−1 cancels its entire possible contribution. To certify an odd apex is 1 it is sufficient that the total toll cover z_0 and every suffix toll cover its preceding possible restart. This keeps precisely the distinction between initial defect and intermediate restart. If d_t is not known exactly but certified in [l_t,u_t], replace d_t by l_t in each sum and by u_t in each restart. The resulting formula is an upper bound. One may compute those intervals using the parity-toll certificate or exact small blocks.

A convenient special case: if every even cell in a region is ≤2, then each odd cell is classified by its unique odd-chain arrival height and the count of siblings equal to 2, rather than optimizing over a tree of routes. The even-sector bound and the required tolls for arbitrary primes remain open.