# The first pure singleton obstruction has Q = 165

[Hardy's six-deviation seam](https://github.com/eliottcassidy2000/math/blob/ff54d54d100f9a088e0429467e58ba7de1197c5c/research/hardy-pollock-six-deviation-multiplicative-seam.md) asks for a named singleton that blocks every reflected packet but not a non-reflected one. Here “pure” means that there is at least one reflected packet of six distinct positive indices before applying the singleton filter, and *every* such reflected shape contains the singleton offset. We minimize under the stronger center-independent restriction that the offset blocks all distinct three-square shapes, without using the positivity fence.

Put O(n)=(2n³+n)/3. Six distinct deviations with sum and cube sum zero and square sum 2Q give the target 6O(a)+4aQ+O(c). For Q=165 the deviations (-11,-5,-4,2,8,10) work. The only triples of distinct positive squares with sum 165 have roots (1,8,10) and (4,7,10). Both packages use offset −10, which the non-reflected packet avoids. With a=16 and c=6, the seven positive distinct indices are (5,6,11,12,18,24,26), giving 27,122. Both reflected shapes obey positivity at this center without the singleton restriction.

There is no smaller Q in the stated sense. The complete non-reflected census up to Q=165 is the following up to overall negation:
- Q=110: (-9,-5,-1,0,7,8); reflected roots (1,3,10), (2,5,9), (5,6,7).
- Q=125: (-10,-4,-2,0,7,9); reflected roots (3,4,10), (5,6,8).
- Q=165: (-11,-5,-4,2,8,10); reflected roots as above.

The first two lists have empty intersection. To replay, let B=floor(sqrt(330)). Enumerate all increasing triples in [-B,B] with squared sum at most 330 and bucket by (sum,cube sum). Join opposite buckets, requiring every element in the first triple to be less than the smallest in the second. Discard joins with total squared sum >330 and joins invariant under negation. For each recorded Q enumerate 1≤x<y<z≤floor(sqrt(Q)) with x²+y²+z²=Q and intersect their root sets.

## Infinite dyadic family; the singleton is forced

Scale the deviations by k=2^t, use dyadic a>11k, and take c=a−10k. In every representation of 165k² by three integer squares all three roots are divisible by k: if 4 divides the sum, all three roots are even, and induction applies. Thus every distinct reflected packet collides with the singleton. A different singleton at the same center cannot evade the collision. The constructed target is below 7O(2a)<O(4a), so any singleton has index less than 4a. The reflected pairs contribute 6O(a) mod 4a, and O(x)−O(y)=(x−y)(2(x²+xy+y²)+1)/3 has the same 2-adic valuation as x−y. Hence c is the only possible singleton at center a. Taking a=16k gives 27088k³+34k.

The chart gains a target at its named center, not necessarily against other centers. This gives no improvement to a global density claim and is not a proof of Pollock.
