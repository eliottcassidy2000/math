# Two shore edits permit at most two extra reads, sharply

The [two-edit quartic onset](https://github.com/eliottcassidy2000/math/blob/3d56581eed05e671ed3fa5485e2d9fa2a6dc3b55/research/singleton-verifiers-unpaired-two-edits-quartic-exact-conductor.md) concerns when the cost becomes exactly 2k. The vertical defect has a much smaller sharp bound: **every slope-two bank with both reference shores and at most two edits per support obeys 2k≤B(k)≤2k+2 at every level**, regardless of the number of probes or rivals. This includes unpaired supports. Two extra reads are genuinely needed.

## Direct rounding of the two shores

Let S and T be the complementary reference supports. Take a fractional optimal cover at demand k+1. Both shores have total k+1 since the slope is two. Round each shore independently to its exact original total by rounding every coordinate to its floor or ceiling: the fractional parts in that shore add to an integer, exactly the number of ceilings to take. In particular every integer coordinate is unchanged.

A support obtained only by addition imposes no new restriction. For a support obtained only by deletion, all its deleted coordinates have fractional weight zero: its reference already weighs exactly k+1 and the support must still meet that demand. These coordinates stay zero. The remaining supports are one-for-one swaps. If the fractional removed and added weights are u and v then v≥u. After rounding, the added weight is at least floor(v), while the removed weight is at most ceil(u); their difference is at least −1. Thus each swap support retains at least k and the integral total is 2k+2. No relation between the rounding choices on the two shores is needed.

More generally, with at most s edits, the same exact-shore rounding at demand k+s−1 gives B(k)≤2k+2(s−1) for s≥1. Indeed the change of the modified-minus-reference sum under rounding is strictly less than s in magnitude, so that integral difference is at least −(s−1). This uses the fractional inequality for the actual support, and works equally for either reference shore.

## Complete swap bank: exact costs, not just a lower witness

Take r probes in each shore, r≥3, and install both reference supports and every one-for-one swap in either direction. Equal fractional weights k/r give slope two. The exact integer cost is
```
B(k) =
  2k       if k≡0 mod r,
  2k+1     if k≡−1 mod r,
  2k+2     otherwise.
```
At exact cost 2k both shores are tight and every opposite-shore pair compares both ways, so all weights must equal k/r. At cost 2k+1 assume S is the shore of weight k and T weighs k+1; the other orientation is equivalent. Every T weight is at least the maximum S weight, which is at least ceil(k/r). Hence k+1≥r ceil(k/r). Outside the exact residue this is possible only at k≡−1 mod r. In that case use T weights all ceil(k/r) and all S weights the same except one lowered by one. All swaps are covered. The remaining residues require at least two extras and the rounding argument supplies them.

Thus two edits can already produce a defect curve with values 0,1,2, even though its height never grows with probe count. This complements both the [quartic onset bound at two edits](https://github.com/eliottcassidy2000/math/blob/0ce41f47d791036d7d0220173df5b102441e01fc/research/singleton-two-edit-quartic-full-defect-onset.md) and the [square-root worst defect of unrestricted linear-size banks](https://github.com/eliottcassidy2000/math/blob/54838cf733df58dd0ad4df32cb60cc5763057483/research/riemann-singleton-anti-hadamard-defect-square-root.md). These are repeatable singleton verifiers, not fixed cyclic probes.
