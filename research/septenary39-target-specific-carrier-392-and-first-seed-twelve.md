# Target-specific cofinite Fano carriers: scale 12 first, 392 rows at scale 16

The [full-rank invariant seed test](https://github.com/eliottcassidy2000/math/blob/ea94c37a9048801111a454f88e2f128d5ec37b26/research/septenary39-cofinite-scale-sixteen-positive-support.md) first succeeds at scale 16 on 508 distinct rows. The [order-seven target test](https://github.com/eliottcassidy2000/math/blob/2ff422cb0821c785f43674a54d5d931ec54de27b/research/septenary39-minimum-eight-lift-pool-odd-scale-490.md) however only asks whether D, not the full lattice, is in the supported integer span. Applying that test to supports of single fully Fano-invariant seed banks yields:

| Seed scale | Invariant multisets | Distinct carriers | Least carrier with signed D |
|---:|---:|---:|---:|
| 8 | 12 | 12 | none |
| 12 | 228 | 228 | 410 (unique at that size) |
| 16 | 1842 | 1811 | 392 (three at that size) |

Scale 12 is therefore the first **single invariant seed** that supports an unrestricted signed scale-one correction. At scale 16 the narrowest eligible carrier is only 392 distinct permutations, less than the two-minimum-lift pool of size 490; these are different optimization classes. The 392-row carrier has a strictly positive seed at scale 16 and a signed scale-one certificate on the same rows, already with order-seven symmetry. Positivity at scale one is not established. In fact, for this specific carrier the search in the order-21 normalizer rules out scales 1–15, and 16 works. [The unrestricted-carrier normalizer supports 3–5](https://github.com/eliottcassidy2000/math/blob/5a24d6c29418f50290fbbcd25c100048c235313e/research/septenary39-singer-normalizer-all-scales-from-three.md); shrinking the carrier changes that threshold.

## Exact test
Enumerate the seed multisets using [the minimum-lift cell recursion](https://github.com/eliottcassidy2000/math/blob/ca343eb82eeaab48f143e43f200b8b5e88fbf623/research/littlewood-septenary39-outside-all-minimum-invariant-lifts.md), substituting scale d before calling liftCounts. For each distinct full-orbit support, project to the Singer-invariant integer system with 175 target cells. The order-seven sum followed by Bézout with d is exact for all three scales since gcd(7,d)=1. The class of D in the supported lattice is killed by d. Thus the modular elimination in the linked order-seven replay detects every obstruction at powers of 2 up to the certified 1024-bit bound. For d=12 this is only a necessary test; on its first surviving carrier the integer test succeeds as well. Implement the integer check by selecting a nonzero row, taking the gcd of that row across the remaining columns using unimodular column pairs, dividing the target by the pivot if possible and clearing that pivot from the residual target. At d=12 the 410-row carrier has 62 Singer columns, 60 pivots, and zero residual target after exact gcd elimination. A two-primary survivor at smaller size does not occur. The 392-row target certificate below bypasses modular inference entirely for attainability.

The order-21 nonnegative check is a separate enumeration: on the 392 selected rows, form orbit sums using binary basis-image generators (2,4,3) and (1,4,6), collapse identical constraints (orbit coefficient vectors and D entry), use liftCounts at each positive scale, and check successful rows on all 1,225 cells. The result concerns only this named carrier and subgroup.

## Explicit data
Each pair below gives a permutation as representative and its multiplicity per row in its orbit.

Scale-12 positive seed, full Fano orbits:
```
[["1342756",1],["2143576",1],["1234657",2],["1235476",1],["1254637",1],["1275463",1],["1367452",3]]
```
Scale-16 positive seed on 392 rows, full Fano orbits:
```
[["2143576",4],["1234657",2],["1275463",1],["1543276",2],["1237654",2],["1247356",1],["1256437",2],["1367452",4]]
```
Signed D on the 392 rows, order-seven (basis images 2,4,3) orbits:
```
[["2143576",5],["2541763",8],["2143765",6],["6542713",7],["4173265",4],["2431576",12],["1234657",-6],["1254367",-10],["1627345",-6],["1456327",-10],["1652347",-8],["1356724",-8],["1275463",-7],["2416537",-8],["1632754",-7],["4125367",-9],["1276543",-4],["1634725",-4],["1437625",-6],["3526714",-7],["1543276",1],["4512763",2],["2173564",4],["2435716",1],["1237654",1],["3125647",9],["1325467",3],["2754631",7],["3652147",2],["1326754",5],["1247356",3],["1523647",-5],["1645237",-5],["3245617",-2],["2675134",7],["2615374",-4],["1327564",1],["1754236",-2],["3175624",-2],["1253674",-2],["1427653",3],["2516347",4],["3512647",-2],["1326475",1],["1526374",-2],["1745326",-2],["2635147",-4],["3574621",8],["3156247",-2],["1736254",1],["1256437",8],["5214637",15],["1657324",9],["1265347",10],["3756124",10],["7625341",14],["1367452",12],["1725634",20]]
```
For each list expand each orbit once per representative. For each source triple increment the transport cell for its image by the row multiplicity. The three arrays of all 1,225 cell totals are exactly 12D,16D,D respectively. The order-seven orbits in the last list are distinct and all lie in the stated 392-row carrier. Repeating the positive seed clears negative entries of signed representatives modulo 16, giving an explicit finite argument for cofiniteness on the carrier.
