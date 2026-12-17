# The distance spectrum of the aligned Pascal optimizers

Use the [aligned optimizer classification](https://github.com/eliottcassidy2000/math/blob/f2a343b837d8ae1635a0aa68573bc1536596c2fc/research/gilbreath-pascal-minimum-deficit-optimizer-splits-and-aligned-census.md) over any field. Let n=2^v h with h odd, Q=2^q dividing n and chosen at the balancing scale, and M=n/Q. Write j=|S∩T| for two q-element marks in the lowest v bits. In coefficient Hamming distance, the two optimizer banks have the following exact spectrum:

| Comparison | Distance |
|---|---:|
| product S to product T | 2Q−2·2^j |
| inverse S to inverse T | 2M−2h·2^(v−2q+j) |
| product S to inverse T | Q+M−2·2^(q−j) |

For a fixed mark S, the number of T at intersection size j in any row is binom(q,j) binom(v−q,q−j), with impossible j excluded. When Q=M the banks coincide and only one row is needed. The spectrum is independent of the field, not just of characteristic two.

## Why it reduces to three intersections

The product over S has nonzero coefficients precisely on subsets of S. The signed subset-zeta involution takes it to the vector supported on masks below n disjoint from S. At a mask i, both families' nonzero coefficients are exactly (−1)^popcount(i), so whenever the supports meet the two readings agree there. Thus Hamming distance is the size of the symmetric difference. Products intersect on subsets of S∩T. Inverses intersect on masks disjoint from S∪T: n has h complete low-v-bit cubes, each contributing 2^(v−2q+j) sites. A product and an inverse intersect on subsets of S minus T, all of which are already below n.

When v>q≥1, the minimum distance among distinct minimizing vectors is exactly min(Q,M). A one-bit exchange in a mark attains this within the smaller bank. For a cross-bank comparison use j≥max(0,2q−v), so the intersection is at most 2^min(q,v−q). If v<2q this is at most Q/2. For Q≤M the distance is then at least M≥Q, and for M<Q it is at least M directly. If v≥2q and Q≠M then M is a multiple of Q and at least 2Q; the cross distance is at least M−Q≥Q. At Q=M, n=Q² forces h=1 and v=2q, so each inverse mark is just the complementary product mark. If v=q≥1 and Q≠M there are only two vectors; their distance is Q+M−2. Width n=1 is a single vector.

Consequently at width 24 the six exact optimizers have minimum distance 4 (guaranteed correction of one erroneous coefficient by nearest neighbor); at width 128 the seventy optimizers have minimum distance 8 (three errors). This says how much information the exact optimizer family retains after perturbation, not whether these collars occur on primes. The marks are literal low-bit sets in the [Pascal address derivative](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/pascal-address-derivative-and-sharp-corner-reads.md); normalizing away the common coefficient sign turns the two banks into incidence vectors of two different set systems on those same marks.
