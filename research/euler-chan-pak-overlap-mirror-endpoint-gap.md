# A shorter one-apex family enters the asymmetric mirror gap

The [two-shore endpoint theorem](https://github.com/eliottcassidy2000/math/blob/dbbd15b15dda79d21631f413998345b3f6bad2b8/research/chan-pak-asymmetric-mirror-four-coordinate-law.md) leaves an exact gap between 2N²+3N+1 and 2N²+9N/2+1 at N=2^r, r≥3. A chain **one vertex shorter** gives the exact midpoint for every r≥3. For r≥12, the same shorter family puts at least 2^(floor((r−4)/2)−3) distinct values inside that gap, of order sqrt(N).

Use chain width n=2r+2, with a leading 1 at 0 and exactly one extra 1 at i=r−1. All other bits are zero. In the one-apex inversion formula H=1+2Q, the baseline has H=2^(n−1)+1. The extra mark contributes to Q exactly 2^(n−i−2)−2^(i−2), by summing its outgoing inversions and removing the old inversion from 0. Thus
```
H_mid = 2N²+15N/4+1.
```
This is the integer midpoint, including at r=3.

## Add a paired register without crossing the endpoint

The center is r+1; the extra mark has radius −2. Choose independently any mirror pairs of radii a=4,...,A where A=floor((r−4)/2), encoding their choices by x=Σ_(a selected)2^(a−4). Each pair cancels its own baseline linear change. The pair's interaction with the radius −2 mark is
```
w(a−2)+w(a+2) = 17·2^(a−4),  w(d)=2^max(0,d−2).
```
If D_int denotes the [integer-centered mirror deficit](https://github.com/eliottcassidy2000/math/blob/ce244cf2e72eddfb26e461476382b4fd82dedece/research/chan-pak-one-apex-mirror-deficit-square-root-carry.md), with the center as bit zero, the new count is
```
H(x) = H_mid − 2[D_int(16x)+17x].
```
The bracket increases strictly because D_int is nondecreasing and 17x strictly increases. All marks are valid at this chain width.

For the range, the chosen mirror pairs lie in an interval of length 2A+1. The total weight of all pairs in that interval is 2^(2A)−1, so D_int(16x)≤2^(2A)−1. Also 17x<17·2^(A−3)≤2^(2A) for A≥4. The full decrement is therefore less than 4·2^(2A)≤N/4, far less than the distance 3N/4 from the midpoint to the lower endpoint. The shorter chain gives a second overlapping range, without a second apex or residue-only argument.

This does not fill the entire gap. It supplies one exact marker at every scale and a distinct family growing as the square root of the gap width.
