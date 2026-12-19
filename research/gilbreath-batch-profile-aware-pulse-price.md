# Price a capped Gilbreath batch by where its largest launch can enter

**PROVED for the binary guard after an arbitrary finite prefix.** The [shared batch guard](https://github.com/eliottcassidy2000/abstract-structures/blob/42775245446f16504d6c437736c22f51982e1e0c/abstract-concepts/gilbreath-shared-binary-suffix-many-capped-appends.md) uses one launch cap throughout all k appended edges. The [larger-parent pulse proof](https://github.com/eliottcassidy2000/abstract-structures/blob/2aaae66ef8a57528f0f3f0bd5570e21f69af5a27/abstract-concepts/gilbreath-arbitrary-sparse-binary-tail-pulse-budget.md) actually allows a different bound H_r on each appended edge's height at the entrance depth D of the old binary suffix.

For 1≤r≤k write
```
Q(r,k) = max_(r≤j≤k) 2^popcount(j−1),
K(r,k) = (k−r)+Σ_(j=r,...,k)(j−1),
P(H₁,...,H_k)=max_(r:H_r≥2) [Q(r,k)(H_r−2)+K(r,k)].
```
If all H_r≤1 the batch already starts binary; otherwise more than P boundary ones after depth D cool the entire strip and hence certify every successive apex. The formula is evaluated in one backwards sweep (suffix maximum and suffix sum). No special pattern, spacing, or future choice of boundary ones is assumed.

## Why the origin matters

Suppose an interior cell is still hot. Follow its larger actual parent back through the strip until depth D. It cannot reach the binary outside edge, since every ancestor on this path is at least the hot endpoint height. Its column at D is some r with H_r≥2. Along the path, the sum of sibling heights is the actual difference between the first and last path heights, at most H_r−2. Throughout the path only columns r,...,k are used, monotonically in forward time. Thus there are at most k−r changing-column times; all other path times split into contiguous vertical update segments with no repeated column.

In column j, discard at most j−1 final times of its vertical segment. At every remaining time in the segment the incoming boundary bit is the (j−1)-st forward binary difference of the sibling parity trace, all inside that segment. Its Pascal support size is 2^popcount(j−1), so at most Q(r,k) units of boundary pulse count can be charged to each unit of actual sibling toll, by summing over shifts. Sum the toll over the whole path and add the discarded times. This gives K(r,k)+Q(r,k)(H_r−2), contradicting the proposed reserve. As in the original shared guard, binary closure in the last triangular corner keeps not just the last apex but the earlier ones cold too.

To produce H_r from the actual old edge, one can propagate known upper bounds on the capped appended gaps through the first D depths using max of the two input bounds. A launch at appended index i cannot influence appended index r by depth D unless max(1,r−D)≤i≤r; the old-edge pre-suffix bound only needs to be included for r≤D. If interval bounds are kept instead of just upper bounds, the range of |x−y| on two closed intervals is computed from their endpoint distances and whether they overlap. The ranges can be overestimates but they are safe, and no individual future gap values need be assumed. The formula applies to a fixed promised cap profile or a profile verified against actual prime gaps separately.

## A late high gap need not pay the early high-gap cost

At D=0 take a width-nine cohort with caps (2,2,2,2,2,2,2,2,64). The old uniform-cap theorem uses 540 pulses as its threshold. The profiled price is **132**: paths originating in the first eight slots cost at most 44, and paths that originate in the ninth slot have no switches and have Q=2, K=8, giving 2·62+8. Therefore 133 pulses suffice for this whole capped batch. The generic uniform price counts a possible height-64 launch at earlier columns that this input profile excludes. In a uniform-cap width-nine batch the new formula appropriately reproduces 540. The example is a cap-profile comparison, not a claimed optimal pulse count or an observed prime-gap pattern.

This gives a tighter cohort price for the [prefix renewal scheduler](https://github.com/eliottcassidy2000/abstract-structures/blob/bc881e63a23f558e080f23a2cbfd6b0c77681031/abstract-concepts/gilbreath-all-width-prefix-syndrome-guard-248.md) when individual bounds at the entrance really are available. For the unmarked case where every initial edge may carry the same cap, the all-width uniform guarantee and the open replenishment problem are unchanged. No unconditional maximal-prime-gap bound is obtained.
