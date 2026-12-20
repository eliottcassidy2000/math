# Every higher Gilbreath height has the same two-tick multiplicity spike

Fix the consecutive-prime ancestry through 80,420,113 and the even apex at depth 4,692,520. Append positive synthetic half-gaps u,v, and let S=2,345,738. For every target integer h≥2 the number of positive v giving height h is:

| Penultimate half-gap u | Number of final half-gaps v |
|---|---:|
| 1 ≤ u ≤ S+h−1 | 1 |
| u = S+h | 1,376,361,802,288 |
| u = S+h+1 | 1,376,364,148,548 |
| u ≥ S+h+2 | 4,692,521 |

The [stable multiplicity](https://github.com/eliottcassidy2000/math/blob/e084027cd6931aa776aea6393c8a4b989f651d3c/research/littlewood-gilbreath-even-apex-zero-bands-sharp-threshold.md#every-higher-apex-height-has-the-same-finite-multiplicity) therefore has a sharp eventual threshold. The intermediate multiplicities are independent of h.

## Extend the dense proof to an arbitrary top height

Invert from the entire nonnegative parity interval with upper endpoint h, not just {h}. If the inverse interval is full up to H, the next center c leaves it full up to H+c whenever c≤H+1. [The binary tail argument](https://github.com/eliottcassidy2000/math/blob/c523c2152d7fa5cae62dde47be0e1a0ac5acbd70/research/gilbreath-full-apex-sharp-dense-to-sparse-two-gap-transition.md) gives last center ≤1 for u≤S (until the center hits zero it spends ones; afterward it alternates). For S≤u≤S+h+1 the last center is u−S≤h+1. Thus for every u≤S+h+1 the first reverse fold preserves the full interval. Each reverse center changes by at most 1 across the binary tail, so closure propagates there. The accumulated tail radius exceeds 6 before the nonbinary collar; that reserve propagates closure across each of its changes, all at most 6. The resulting cumulative fiber is one full parity interval up to T(u)+h, where T(u) is the sum of the centers.

For u≥S+h+2, Littlewood gives the sparse cumulative count C+m·h+floor(h/2), with C=1,375,049,050,961 and m=2,346,260. To count height exactly h, subtract the cumulative count at h−2, which lives on the same parity lattice. If both are dense, their upper endpoints differ by two and the count difference is 1. If both are sparse, their count difference is 2m+1. For the two mixed ticks u=S+h+j, j=0,1, the h fiber is dense and the h−2 fiber is sparse.

## Evaluate the mixed ticks

With u≥S the center sum increases by exactly 2m=4,692,520 for each unit of u. At u=S+2 the verified center sum is 5,502,821,706,495=2K+1, with K=2,751,410,853,247. At u=S+h+j the number in the dense cumulative fiber is therefore
```text
m(h+j−2) + K + floor(h/2) + 1.
```
Subtract C+m(h−2)+floor((h−2)/2) to get K+2−C+mj, as recorded in the table. This is an exact finite statement about one frozen ancestry, with no assertion that the two varied gaps occur consecutively among primes.

## No missing heights when the penultimate gap varies

Fix v and let u range over all positive integers. Then the attainable heights comprise **every** nonnegative integer of parity v−1 up to the [sharp envelope](https://github.com/eliottcassidy2000/math/blob/4d0590b884e23ef792f3ce007dfc732f7b3a3191/research/euclid-gilbreath-unread-penultimate-exact-height-envelope.md). The minimum height of each parity is attained by [Gauss's first-band sweep](https://github.com/eliottcassidy2000/math/blob/978b3b939b4f8543d613335072f83d5f16e2715f/research/gauss-gilbreath-even-apex-best-case-all-final-gaps.md). For a higher h≥2 of the right parity, the envelope permits it exactly when v≥W+h, where W=1,172,685.

Let L_h(u) denote the lower endpoint of the slope-two moving band of the sparse cumulative h fiber. By the paired-band construction its center is 2u−B_0 and its radius is R+h for a fixed R independent of h. Set u_0=S+h+2 and A=L_h(u_0). For v≥A of the right parity, take u=u_0+(v−A)/2. The point v is precisely the lower endpoint of the cumulative h band, hence absent from its narrower cumulative h−2 band and from every other band (all cumulative h bands are disjoint). Its height is h.

For W+h≤v<A instead take u=u_0−1. The cumulative h fiber is still dense. The cumulative h−2 fiber has stationary endpoint W+h−2, and its first moving band starts at L_(h−2)(u_0−1)=A: lowering u subtracts 2 from the band center and lowering the seed subtracts 2 from the radius. So this v is in neither part of the h−2 fiber. It lies in the dense h fiber because its cap T(u_0−1)+h is at least 2u_0−2−B_0+h, the sum of the first two centers plus h. This is at least A=2u_0−B_0−R−h for h≥2. Therefore v has height h here too.

This exhibits a positive penultimate gap for every permissible height; no assertion is made about prime realizability of the two synthetic appends.
