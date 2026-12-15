# Full fourth-moment control really needs 25 inputs, already at modulo 64

[Shannon](https://github.com/eliottcassidy2000/math/blob/1769413789feaac3c26a85180b1ba4873d053449/research/roth_fourth_moment_full_marked_chart_and_sharp_25_slots_20261215.md) proved that 25 inputs always suffice for full control on a four-marked chart, but left open whether 24 inputs could work off that nonsingular chart. They cannot. At 24 inputs one bit above the mod-32 observation detects a forbidden target even when **no** residues are required to be marked. Thus 25 is the sharp unrestricted universal threshold for specifying the first three moments exactly and the fourth either mod 64 or exactly.

Write `(S,Q,U,R)` for the four moments, and `I=2U−4S+Q, J=R−2Q`. Use the exceptional coarse label with base `(S,Q,I,J)=(8,12,20,12)`, produced by four 1s and two 2s. The target `(S,Q,U,R)=(12,20,24,84)` has `(S,Q,I,J)=(12,20,20,44)`, hence the same coarse label. In the normalized half-step coordinates, the changes from base, reduced mod 2, are
```
(α,β,γ,δ) = (ΔS/4,ΔQ/8,ΔI/16,ΔJ/32) = (1,1,0,1).
```
It is enough to reject this label at precisions `(8,16,32,64)` *in the coupled coordinates*. In particular this rules out the stated exact lower moments with the fourth only mod 64.

## Four possible singular charts, each of which misses that bit

At length 24 the odd count a is 4 or 20. Write b for the number of 2's, c for the number of 3's among representatives 0,1,2,3. The earlier mod-(4,8,16,32) label fixes `(b,c)=(2,0) mod 4` when a=4, or `(0,2) mod 4` when a=20. Thus:
- a=4: c=0 or 4, and b=2,6,10,14,18. The supports are {0,1,2} or {0,2,3}.
- a=20: b=0 or 4, and c=2,6,10,14,18. The supports are {0,1,3} or {1,2,3}.

Under a shift from r to r+4h, that slot's increment in `(S/4,Q/8,I/16,J/32)` modulo 2 is `(1,r,binom(r,2),1_[r=0 mod 4])·h`. This is the **value** row, not the Jacobian; it follows by expanding the four powers and using h²=h mod 2. Therefore the four supports above force, respectively, the affine equations below after restoring the seed offsets:
```
{0,1,2}: δ = α+β+γ
{0,2,3}: δ = α+γ+1
{0,1,3}: δ = α+β
{1,2,3}: δ = 0
```
To check all offsets, representatives `(a,b,c)=(4,2,0),(4,2,4),(20,0,2),(20,4,2)` have normalized offsets `(0,0,0,0),(2,4,13,8),(4,3,4,3),(6,5,7,4)`. Increasing b by 4 changes the offset by `(2,2,3,1)` (used only in the first two supports), and increasing c by 4 changes it by `(2,4,13,8)` (used only in the last two). Each increment lies in its support's homogeneous hyperplane, so the four equations apply to every feasible seed. Substituting (1,1,0,1) fails all four. This is a necessary obstruction for every lift, without freezing or prescribing any input.

The target is attained at 25: use the `(a,b,c)=(20,4,2)` seed with an additional zero. It has all four residues and retains the base coarse label. Shannon's unit-Jacobian chart then gives an exact 2-adic solution. His argument gives a 25-input upper bound for all compatible labels. Zero padding turns the 24-input obstruction into one for every shorter tape. A direct finite replay generated all 20 feasible mod-four seeds at 24 and found exactly the indicated missing bit-vector among the sixteen refinements over this exceptional label.

Together with the [sharp mod-32 threshold](https://github.com/eliottcassidy2000/math/blob/6297da4baef5e2f256fe4d14cce410e2d293e50b/research/heraclitus_roth_mixed_moment_six_slot_cutoff_20261215.md), the fourth-read budgets are 17 at mod 16, 21 at mod 32, and 25 at mod 64 and every higher precision. This remains a local arithmetic moment model, not a claim about the number of permitted Roth slips or the construction of a global shtuka.