# The e=2 timer: last-block delay and exact deposit clock

In the [ordinary e=2 countdown](shannon-perfect-rotation-e2-ordinary-countdown-affine-binary-carry.md), the terminal live group is
```
L_1 = F_p² ⋊ F_p^×    (scalar action).
```
It is **not** F=AGL₂(F_p). Both are centerless, but the linear quotient of L_1 consists only of scalars. Exactly one ordinary Aut sends L_1 to F: the scalar subgroup is characteristic as the image of conjugation on the characteristic translations, its normalizer is GL₂, and the cocycles are principal by inversion. The exact first centerless time T+2 is unaffected.

At that first centerless time the bank has T−1 full affine blocks and still one distinct scalar block L_1. It cannot yet be treated as an interchangeable affine block. In fact the earlier product separation still applies: L_1 is solvable, so it is the centralizer of the bank's perfect residual after separating the perfect residual of J. Since Z(L_1)=1, there are no cross shears. Therefore the first step after centerlessness normalizes the existing T−1 block phase group and **then** appends the last newly full affine block. That makes its phase group precisely P_T as defined by the old deposit rule. Only subsequent steps use the no-deposit rule. In particular T=2 has third step J×L_2, fourth step J×F×L_1, fifth step J×F², sixth step J×(F²⋊C_2), which is complete. The claimed upper bound on further rungs can safely be increased by one to 1+floor(log₂ T); this example needs the extra step.

## Exact clock during deposits

Index the old recurrence P_h by the number h of deposited full affine blocks. The transition into P_h carries from size 2^a into size 2^(a+1) precisely at
```
h = 2^(a+1)j + (a+1),   j=1,2,3,...
```
For a=0 a fresh singleton arrives at each step and the singleton count alternates 1,2, giving carry at h=3,5,7,... . Inductively, size 2^a receives a new block at h=2^a j+a. For a≥1 these arrivals are at least two steps apart. The second arrival fills that size to two; exactly one step later the normalizer merges the pair, before the next arrival. Thus the output times are every second arrival plus one, the formula above. This is a closed clock, not a scan of a deposit tape.

The distinction is structural: entering the centerless regime ends the p-primary countdown, but the last deposited leg changes type only on the next step. An unordered count of centerless legs would identify fourth and fifth steps at T=2 incorrectly. This is the fourth-port distinction after the live center has already vanished.
