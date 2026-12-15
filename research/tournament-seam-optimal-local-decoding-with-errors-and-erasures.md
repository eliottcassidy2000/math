# Optimal local correction of the tournament cross-duad seam code

Start with the [all-order distance and single-arc minimum words](https://github.com/eliottcassidy2000/math/blob/a7aa7fcd9db8c43100d591c64e8151b81b547ad9/research/tournament-cross-duad-seam-distance-all-orders.md). Fix one named seam (ab|cd), with (m=n-4) spare labels, and put (d=(n-2)(n-3)). A seam is the XOR of the four physical arc-flip bits between its duads, relative to a reference tournament.

**Theorem.** With at most (e) errors and (s) known erasures, the exact size of the smallest fixed query bank that recovers this one seam is

```
Q(t) = max(2t-1, 4t-4m-5),  t = 2e+s+1 <= d.
```

For (t>d), even the full bank cannot guarantee recovery. Decoding is a majority of disjoint XORs of at most four bits, not a nearest-codeword search. This works also at (n=4), where the bank is the three K4 seams. At (n=5), two wrong replies cost eleven reads to recover a specified seam, versus fourteen reads to recover the whole quotient.

## Packing the repairs

Write a seam as (uv|wz). A block is a list whose XOR is (ab|cd). Take the following blocks:
- One singleton containing the target.
- One pair ((ac|bd,ad|bc)).
- For every spare (x), two pairs: ((ab|cx,ab|dx)) and ((ax|cd,bx|cd)).
- For every spare (x), two quadruples:
  ((bc|dx,ad|cx,ax|bd,ac|bx)) and
  ((bd|cx,ac|dx,ad|bx,ax|bc)).
- For each **ordered** pair of distinct spares (x,y), the quadruple
  ((ax|cy,ax|dy,bx|cy,bx|dy)).

The identities follow by expansion: every off-target arc cancels, and each of the four target arcs appears exactly once in each block. No seam is reused: the blocks with zero spares partition the three core seams; for one spare the four triples of anchor labels give twelve different seams, partitioned by the four displayed blocks; with two spares each seam specifies its ordered spare pair by the anchor shores. There are (1+(1+2m)+(2m+m(m-1))=d) blocks. Read the shortest (t). An erasure drops at most one block, and a wrong bit corrupts at most one vote. The cost is (2t-1) while pairs remain, then (4t-4m-5).

## Why no smaller fixed bank works

Use four independent tests against the zero word: flip each of the four target arcs on its own. The fixed bank must see at least (t) differences for each such test, or erasing up to (s) positions and splitting the remaining differences between the two error budgets makes the two target values indistinguishable. Charge each queried seam by the number of target arcs it sees. The target itself sees four. Every other seam sees at most two; exactly (4m+2) seams see two (two other core seams and one for each triple of anchors and spare). With two spares at most one target arc can occur. Thus the credits of a bank of size (q) are at most both (2q+2) and (q+4m+5). As (4t) credits are necessary, both bounds follow. A single arc has only (d) available differences globally, proving impossibility beyond (d). At full strength the construction uses all and only seams meeting the four target arcs.

## Whole marked quotient without a global code search

Fix anchor (0). Use triangle bits (T_{ij}=x_{0i}+x_{0j}+x_{ij}) on edges of the remaining complete graph. The seam (0a|bc) compares (T_{ab}+T_{ac}). A spanning tree in the line graph provides (n(n-3)/2) seam bits; recovering them individually gives all triangle labels up to a common bit, which is exactly the remaining converse ambiguity after fixing switching at (0). Decode the entire quotient in (O(n^2(e+s+1))) coordinate operations, (O(n^4)) at the largest tolerable radius. The single-seam read optimum does not assert a minimum joint query count for all seams.

The proof combines the atlas's [partition before inversion](https://github.com/eliottcassidy2000/abstract-structures/commit/a6badffd7b313a60e1652166e2d778dd2d59f34a) with [shared-position erasure accounting](https://github.com/eliottcassidy2000/math/commit/f252fe20461cb978b53887aae33335e8ef1627a5). The [Gewirtz shell reconstruction](https://github.com/eliottcassidy2000/math/blob/264037559717925ef191b00393a8f25a1c3d8cfc/research/gewirtz_unmarked_shell_intrinsic_reconstruction_20261214.md) uses a related local-motif move to recover *unmarked* labels; here the target labels stay fixed, and the local motif repairs its bit, not its names. Symbolic XOR expansion, uniqueness of queried coordinates, and the prefix-cost formula were checked for all 36,848 blocks in orders 4 through 50. Neither the repair nor its credit lower bound discards the distinction between binary seams and integral three-primary return.
