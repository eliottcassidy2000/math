# Two inherited fringes leave only a polyloglog exceptional set

The [one-discarded-translate repair](https://github.com/eliottcassidy2000/math/blob/969e7d1db2c00f356e8428e342ee67a4d4afddfc/research/pollock-octahedral-first-discarded-block-fills-most-holes.md) gives an O(X^(4/9)) exceptional count. Keeping **both** translations of the preceding repaired fringe lowers this to O((log log X)^2), at the same number of slots and order of total index.

Use the notation and identities from the [maximal-block ladder](https://github.com/eliottcassidy2000/math/blob/95bf660990169bdefa9a4fcc26ef65fdef168210/research/pollock-octahedral-spare-slot-ladder-exact-gaps.md). Let D_j=[C_j,C_(j+1)-1] and I_j=[C_j,B_j]. Let T_j be the subset of D_j consisting of I_j plus the two translations of T_(j−1) by O(H_j) and O(H_j+1), intersected with D_j. Start at any sufficiently large stage with T_j=I_j; one initial repair to enter the two-piece regime is enough. Every element of T_j has the stage's usual number of distinct positive indices, with cap at most H_j+1. Indeed the previous repaired cap is at most H_(j−1)+1, strictly below each new selector for all large j. The total index remains O(H_j), as the cap sequence grows at least geometrically.

Mark a hole by its offset after B_j, and let E_j be the offsets of D_j absent from T_j. Set Q_j=q(H_j), δ_j=Q_j−L_(j−1) >0. The two translations give these exact identities:
- Shifting by O(H_j+1) places the old main interval against offsets δ_j+1 through Q_j. The offsets strictly greater than Q_j are the old fringe, shifted by Q_j, since the new gap has length G_j=Q_j+G_(j−1).
- Shifting by O(H_j) places the old fringe at offsets 1 through G_(j−1). In this region the omitted offsets are exactly E_(j−1).

For large j, δ_j≤4H_j while G_(j−1)∼2H_(j−1)^2 and Q_(j−1)∼2H_(j−1)^2. Because H_j∼H_(j−1)^(3/2)/√3, we have δ_j≤min(G_(j−1),Q_(j−1)). Also G_(j−1)<Q_j, so the lower translation cannot touch the far piece. Hence, at every such stage,
```
E_j = (E_(j−1) ∩ [1,δ_j]) ∪ (Q_j + E_(j−1)).
```
After one transition the lower pieces L*_j=E_j∩[1,Q_j] are nested finite sets: L*_j=L*_(j−1)∩[1,δ_j]. In particular they stabilize, say to size c. The upper piece carries every preceding hole unchanged. Thus |E_j|=|E_(j−1)|+c eventually, including the possibility c=0. Summing over j≤log log X / log(3/2)+O(1) gives the claimed O((log log X)^2) missing totals. More precisely, at right endpoints of full fringes the leading quadratic coefficient in log log X is c/[2 log²(3/2)] if c>0. If c=0 the count is O(log log X). Counts for intermediate X lie between adjacent endpoints. The preserved upper copy means this repair alone cannot turn any existing nonempty sufficiently large fringe into a full tail.

The key is to translate the *repaired* preceding bank, not just its largest interval: the old port is carried exactly and the new obstruction becomes a nested subset of a fixed finite initial defect. This is not a fixed-slot theorem or a proof of Pollock's conjecture.
