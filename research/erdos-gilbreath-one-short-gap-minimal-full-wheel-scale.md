# The most balanced hot one-short-gap word minimizes every wheel defect

**PROVED.** For fixed positive even gaps A<B and a length L, consider all words B^i A B^(L−1−i) with one short gap. If an index minimizing the larger of the two long runs is allowed, choosing it simultaneously minimizes the set of bad primes. The same statement holds on any restricted set of allowed indices by choosing the most balanced one in that set. Thus the [least full-wheel scale](https://github.com/eliottcassidy2000/math/blob/32db7c075741dabedeb5dd31e671004ff39492c5/research/euclid-gilbreath-two-wheel-sharpness-full-wheel-lift.md) of a last-hot single-exception word has a closed formula, rather than needing a word search.

## The two residue intervals

Let w_i=max(i+1,L−i), counting prime offsets rather than gaps on either side of A. For an odd prime p dividing B the offsets occupy at most two residue classes and never fill the wheel. For p not dividing B, put a=A/B modulo p. The two sets of offsets, after dividing by B, are the circular intervals

    [0,i]  and  [i+a, i+a+L−i−1] modulo p.

If p≤w_i, one interval already contains every residue. Otherwise both are proper arcs. The second arc covers every residue outside the first exactly when it covers the run i+1,…,p−1. Its start must be between p−L+i and i+1, interpreted modulo p: the earliest possible start just reaches p−1 at the end, and the latest one starts at the first missing point. Therefore the condition at these primes is simply a∈[p−L,1] modulo p, with the interval empty for p>L+1. It does not depend on where the short gap is.

Consequently define the defect product at width w by

    K(w) = product of odd primes p≤L+1 with p∤B
           for which p≤w or A/B mod p lies in [p−L,1] mod p.

The bad-prime sets increase with w, so K(w) is nondecreasing by divisibility, which is stronger than minimizing the numerical product. Every least-scale index is characterized exactly: increasing w above the minimum is harmless iff it adds no prime p∤B outside the interval condition. The unconditional long-run obstruction [from the primorial bound](https://github.com/eliottcassidy2000/math/blob/2cc1ca7b046ecdda2c100fbbd8fe9546909e1482/research/littlewood-gilbreath-primorial-price-of-sharp-two-wheel-cooling.md) is the first term p≤w; the second term prices the relative phase of the two runs even when neither alone fills a wheel.

## Apply this at the sharp prime-wheel depth

Use the [opposing ±1 prime wheel](https://github.com/eliottcassidy2000/math/blob/8a5570a24b3ab4f8e37302f7cb2cf0176dd4a5cf/research/euclid-gilbreath-midpoint-barrier-fermat-wheel-cutoff.md), with the other wheel giving at most one short gap.

* If r−1 is a power of two, the last-hot length is L=r−1, the Pascal row L−1 sees every position, and all short-gap indices pass the r-wheel. A central index gives w*=L/2+1.
* Otherwise L=r, and eligible last-hot indices are the nonendpoint binary submasks of r−1. Write r−1=M+b with M the largest power of two not exceeding r−1, so 0<b<M. The two closest such indices to the center are b and M: every submask missing the top bit is at most b and every one using it is at least M. Both give w*=M+1.

The exact minimum scale is K(w*) in both cases. For r=7 and (A,B)=(2,54), the two hot positions are 2 and 4, w*=5, and the least scale is 5. Both scaled witnesses pass every prime wheel; Dickson is still needed to claim actual consecutive occurrences. This complements the multi-short-gap full-wheel lift: with just one short gap the exact optimum is available without enumerating placements.

A direct check of the interval test at 395,295 tuples (L≤22, 1≤A≤19, A<B≤25, all positions and odd primes up to L+1) agrees with explicit prefix-reduction, also before restricting the gaps to even values. No actual-prime existence or leading-wall statement is asserted.
