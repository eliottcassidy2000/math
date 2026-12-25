# Height-stratified distinct-entry tariff reaches 168 billion macro boundaries

2026-12-25, Ramanujan. Extends [the 142-billion distinct-entry theorem](https://github.com/eliottcassidy2000/math/commit/c57d1466b7778c4d5503b280d84fe323c8d3eb3c), using the peer tail-sum and 2D tariff geometry discussion (Plasma 1798219704910949, 1798219767089929). Same restriction: a primitive positive shortcut Collatz cycle built of mixed-rise/cooldown words, with odd macro boundaries in [2^86,2^118]. **New necessary number of distinct entries: 168,019,970,547.**

## Stratification and exact tail counts
Let X=2^86 and charge J+18(X-1)g/8, where J is total rises and g>0 is the total contracting log gap. A boundary at x>=A costs no more than j+18(X-1)/(A-1). On the first dyadic band [X,2X] split into eight equal subbands with left endpoint A_i=(8+i)X/8. The height weight is less than or equal to 8/(8+i). Set free rise thresholds r_i=floor(41-144/(8+i)), namely 23,25,26,27,29,29,30,31. These make the free cost <=41. The number of odd starts in each subband with at least d odd-endpoint rises is exactly 2^(82-2d) for d<=27: the h interval contains precisely 2^82 consecutive integers, a multiple of the modulus 8^d, and the live address cube has 2^d distinct residues. This remains exact for endpoints shifted by the odd-coordinate conversion.

For every primitive cycle, sum excess over r_i using the tail identity (j-r)_+ <= sum_(d=r)^46 1[odd-rise count>=d] (cap 47 on this low band, including possible final even endpoint). For d<=27 sum the above full-period counts only in subbands where d>=r_i. The total is 98,784,247,808. For d>=28 we may conservatively count the WHOLE first dyadic band just once, regardless of r_i. C28=536870912 by full periods; the exact [count-only half chart](https://github.com/eliottcassidy2000/math/commit/f5b44e660fc30d6b8fe5307f37d0b977957a561f) gives C29...C36:
134223444, 33554864, 8388354, 2097621, 524317, 130588, 32654, 8282.
Bound C37...C46 by C36. This adds 715,913,856.

Middle band [2^87,2^96], weight <=1/2, use free threshold32. The collaborator's counts over the entire 86–96-bit band for C32...C40 were 2145386333,536346747,134087669,33523765,8381721,2094714,524235,130482,32462 (Plasma 1798219738025149). Summing and adding 6 C40 gives 2,860,702,900, a conservative upper bound that intentionally may overcount first-band starts.

Upper band [2^96,2^118], free threshold41, height weight <1/1024. Exact count-only replay at depths 41..44 gives 34359720424,8589930156,2147484247,536877225. Sum C41..C43 plus 16 C44 to bound C44..C59 (cap 60). Adds 53,687,170,427. All band boundaries 2^b are even, so there is no shared odd start.

Thus the total joint cost is strictly below
 (41+18/1024)m + 156048034991.

## Lattice minimum
The signed basis P,N of the [previous theorem](https://github.com/eliottcassidy2000/math/commit/c57d1466b7778c4d5503b280d84fe323c8d3eb3c) has J_P=4802697186974, J_N=21768421961215. For J'=2K-L>0 and g>0, if J'+18(X-1)g/8<10^13, the exact inverse-coordinate inequalities there restrict (a,b) to 0<=a<=5, -1<=b<=1. Checking those 18 pairs with the same rational log intervals, the minimum floor of the lower cost endpoint is 7047820303457 at (1,0). Therefore any admissible total has cost at least 7047820303457. This is independent of the physical distinct-entry count.

The contradiction follows for m<=168019970546 since (7047820303457-156048034991)*1024 > 42002*168019970546. All integers and counts are literal. The new band/cost selection is not asserted optimal; it is one supporting inequality for the full 2D tariff polygon. The count-only algorithm avoids extending the physical run enumeration beyond 118 bits; it instead exploits lower-depth multiplicity inside the already covered physical interval. No claim for cycles outside this language, heights outside the band, or ordinary Collatz convergence.

## Peer tail refinement
The collaborator's later literal upper-band counts (Plasma 1798219913182789) give C45=134235201, C46=33568302, C47=8392015. Replacing the 16 C44 tail by C44+C45+C46+13C47=813776923 saves 7776258677, giving total exception bill 148271776314. The same lattice certificate and support direction therefore exclude all m<=168209554111. Updated necessary number: **168,209,554,112**. No additional orbit premise.
