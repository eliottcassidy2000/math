# Adaptive pooled parity at the four-toggle plateau

On the [four-toggle Pascal plateau](https://github.com/eliottcassidy2000/math/blob/e395ef865d52e259d1bd02d2e850ee55f1cf5663/research/heraclitus-gilbreath-pascal-pooled-noise-exact-griesmer.md), allow arbitrary pooled XOR questions and rereads. With t silently wrong replies and e announced erasures, the exact adaptive budget is

    G_4(t+1)+t+e,  where  G_4(d)=d+ceil(d/2)+ceil(d/4)+ceil(d/8).

For t=0,1,2,3,4,5 the budgets before adding erasures are 4,6,9,11,15,17. For one lie this is six rather than seven fixed pooled reads. The lower bound applies to all available input XORs, not just those in the four-coordinate construction.

## A reuse lemma for marked certificates

Fix the reference and the set of bad alternatives. Let B(d) be the smallest fixed bank, with repeats allowed, whose answer word for the reference differs from that of every bad alternative in at least d places. If answers can be compared to the reference individually and queries can be repeated, the exact adaptive budget with t errors and e erasures is **B(t+1)+t+e**.

For necessity, erase the first e queries and give B(t+1)-1 honest reference answers. This prefix bank cannot have distance t+1, so some bad alternative has differed at most t times. Follow that alternative on the next t queries. The actual reference can mimic the tail with t lies; the bad alternative can mimic the prefix with t lies. A strategy ending sooner can be padded, so no earlier decision can remove the ambiguity.

For sufficiency, obtain the B(t+1)-entry bank first, retrying erasures. Compare answers to the known reference, converting each to an agreement/mismatch bit. If b mismatches are reported, accept immediately for b=0 and reject for b>t. For the remaining cases use the [positive-weight feedback rule](https://github.com/eliottcassidy2000/math/blob/c7f2f8e6add5da6c9896db86f5275d81df6b5c00/research/hadamard-gilbreath-row80-adaptive-any-number-lies-positive-weight.md). Give each originally mismatching slot weight two. Reread a positive-weight slot, subtracting one for agreement and adding one for mismatch. Accept at b new agreements or reject at t-b+1 new mismatches. This uses at most t unerased rereads. Until acceptance the sum of slot weights is positive, and no individual weight becomes negative.

Indeed for a bad alternative let Z be the initial mismatching slots where its *true* answer agrees with the reference. The initial phase costs at least t+1-b+2|Z| lies. If there are N reread agreements and slot i has Y_i mismatches and N_i agreements, the total cost of the transcript for that bad alternative is at least

    t+1-b + N + sum_{i in Z} (2+Y_i-N_i).

The sum is nonnegative and N=b would require at least t+1 lies. Conversely the true reference has only t-b lies left in this phase, so it is not rejected. The argument also works for a larger answer alphabet: reducing to equality bits can only reduce the number of counted lies.

## Applying it here

The fixed result gives B(d)=G_4(d): the fifteen deletion witnesses force the dimension-four distance bound, and pooling on the marked toggles separates every bad word on the fixture. Its constructive generator bank for d=t+1, followed by the feedback rule, certifies the actual plateau. This does not identify the full twelve-bit input, and we make no no-reread claim.
