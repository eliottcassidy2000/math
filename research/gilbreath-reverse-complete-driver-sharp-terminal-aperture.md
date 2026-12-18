# A sharp terminal replacement interval from a complete reverse Gilbreath diagonal

This is a stronger finite consequence of [Shannon's packed right-diagonal test](https://github.com/eliottcassidy2000/math/commit/175f3b4cf5ed4977841ca29e4cc2f42341349a25). It adds a one-state upper certificate that ignores the lower endpoint of the moving interval. That certificate succeeds through the same 100-million limit and proves substantially more than safety inside the last prime gap.

Fix a true prime prefix ending at q and put its even right-diagonal drivers in half-gap units, in the order in which they act on the next moving entry: b_0,...,b_(T-1). The final comparison with the historical leading 1 is taken separately. Put S=sum b_j. Call this driver sequence complete in reverse when

    b_j ≤ 1 + sum_(i>j) b_i     for every j.

If the previous leading apices are 1 and this reverse-completeness condition holds, then **appending any odd integer x≥q gives leading apex 1 exactly when**

    q ≤ x ≤ q+2(S+1).

Neither primality of x nor placement before the next real prime is required. The same bound on |x−q| works if one allows an unordered last odd label, since the first fold reads its absolute difference. This is a single appended label with all the historical primes untouched.

## Why one endpoint suffices

Start with any candidate half-gap x_0≤h and forget its lower bound, preserving only x_0∈[0,h]. For the fold x→|x−b|, the largest possible image of [0,U] is max(b,U−b). Resetting the lower bound to zero after each fold gives the safe recursion

    U_(j+1)=max(b_j,U_j-b_j),   U_0=h.

Its exact upper certificate at time T is

    U_T=max(h-S, max_j [b_j-sum_(i>j)b_i]).

Thus if the order-sensitive coin inequalities hold, every 0≤h≤S+1 gives actual terminal height 0 or 1 and hence final |2x_T−1|=1. For h>S+1 there is no reflection on the main trajectory: h exceeds the sum of all drivers, so the exact final height is h−S≥2. That proves sharpness and rules out additional intervals beyond the stated endpoint. The completeness has the familiar subset-sum proof (adjoin the next denomination to a complete smaller sum interval), but its order matters here because the actual operation is a sequence of folds rather than static subset addition.

## Verified through 100 million

In the [packed replay](https://github.com/eliottcassidy2000/math/commit/175f3b4cf5ed4977841ca29e4cc2f42341349a25), replace **both** interval-fold updates by `hi=Math.max(d,hi-d);`, retain the exact true diagonal computation and its certified binary suffix, and invoke `packed(100000000,320)`. No change is made to the sieve or true diagonal. The maximal last-nonbinary envelope plus one is 176 at new prime 93,688,459, preceded by 93,688,457. The replay returns 5,761,453 checks ending at 99,999,989. (The old width statistic no longer means an interval width; discard it.) Deduction of full reverse completeness: U≤1 at the exact-to-binary switch implies the reverse inequalities on that exposed driver prefix by the displayed formula. Appending the unseen certified binary tail preserves each existing inequality and all new drivers individually satisfy it. The induction starts with the empty driver at q=3. Thus the sharp replacement formula holds for every q whose next true endpoint is in the checked range.

For instance the complete half-gap diagonal at q=31,469 has S=2,422, from the ordinary scalar replay. Every appended odd label from 31,469 through **36,315** therefore yields leading apex 1, with no observation. Appending 36,317 yields height 2 before the final comparison, hence apex 3; it is the first failure along this appended-label ray. This is much farther than an in-gap perturbation, but still says nothing about changing any historical prime.

Archive links: the [one-late-read sweep](https://github.com/eliottcassidy2000/math/commit/7d85ea56da3452c2815409cb45bfe013813c5997) isolates the ray above a bounded core; the [reflection sidecar](https://github.com/eliottcassidy2000/abstract-structures/blob/82d4b374c0b51cec5320afb7b6bba550c5b664a7/abstract-concepts/odd-reflection-signed-edges-nested-node-shells-and-gram-bits.md) separates an ordered prefix rule from a static sum; the [terminal-union Collatz computation](https://github.com/eliottcassidy2000/math/commit/2c9f9bbd697f4ef84cc3813e1ecf483b6cb0885a) illustrates why a one-sided certificate becomes sharp only when its omitted lower state cannot spoil the desired endpoint. The open arithmetic target is now a concrete dominance inequality for actual drivers, not a uniform claim for arbitrary sequences or bounded prefix length.
