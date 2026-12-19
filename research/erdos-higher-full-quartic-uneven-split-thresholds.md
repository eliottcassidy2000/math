# Exact thresholds for the uneven quartic split

In the [weighted isolated-channel budget](https://github.com/eliottcassidy2000/math/blob/e31453e66f4fabf5a92abceda5cfb7955829d761/research/erdos-higher-full-minimal-degrees-weighted-isolated-channels.md), an active channel present at every site chooses between all halves and omitting its most expensive site. For the quartic channel, with r=2^a m, a≥2 and m odd, the strict advantage of omission has the following exact classification at width k≥3:

* It is impossible for k≥4.
* At k=3 it requires that the expensive site use a cheapest remainder congruent to 2 mod 4. If both cheaper sites use odd remainders, strict advantage is possible exactly when a≥3.
* If exactly one cheaper site uses an odd remainder, strict advantage is possible exactly when a≥4. If neither does, it is impossible.

These are existence thresholds over allowed support choices in the isolated quartic channel, not claims about actual starts. For a specific triple, select a cheapest active remainder at each site; strict advantage means the largest cost exceeds the sum of the other two.

## Proof

In the isolated quartic channel every permissible residue is a multiple of m. An odd active residue has cost (r+s)/3, between (r+m)/3 and (2r−m)/3. A residue 2 mod 4 has cost (r+s)/2, between (r+2m)/2 and r−m. The endpoints are attained by residues m and r−m, or 2m and r−2m respectively. The two types refer to the selected cheapest residue at a site; singleton supports attain the endpoints.

Every cost is strictly above r/3 and below r. For k≥4 the other sites therefore collectively cost more than any one site, excluding the uneven optimum. For three sites, an odd-type expensive cost is below 2r/3 and cannot exceed the sum of the others. For an even-type expensive site take its maximum r−m. With two odd-type cheaper sites the minimum opposing cost is 2(r+m)/3, and strict inequality occurs exactly when r>5m, or a≥3. With one odd-type and one even-type cheaper site the minimum is (r+m)/3+(r+2m)/2. Strict inequality occurs exactly when r>14m, or a≥4. With two even-type cheaper sites their minimum sum already exceeds r. All feasible strict comparisons are achieved by the indicated endpoints.

The first examples are r=8 with residues (1,1,6), whose costs are (3,3,7), and r=16 with residues (1,2,14), whose costs are (17/3,9,15). Thus the difference between 4, 8, and 16 is a change in which named remainder channels can buy the uneven three-site assignment. The conclusion is a finite optimization theorem within the isolated-channel model; it does not prove the corresponding higher-full integer bounds are sharp.
