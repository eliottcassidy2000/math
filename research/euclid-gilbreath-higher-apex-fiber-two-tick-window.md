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
