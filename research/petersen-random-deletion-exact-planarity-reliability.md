# Exact Petersen planar-deletion reliability from the six-label chart

The [repair graph L(K6)](https://github.com/eliottcassidy2000/math/blob/c178c8b2b45bdf0145d1156782e6cd0938cd4167/research/petersen-planar-repair-graph-is-line-k6.md) packages the [sixty optimal crossing schemes](https://github.com/eliottcassidy2000/math/blob/e94bb43511971711dc6365b7b05ea6faea691132/research/harborth-petersen-marked-crossing-census-and-two-exits.md) differently: two deleted edges give a plane remainder iff their labels in K6 meet. Here the object is an arbitrary set of lost edges, not a single crossing scheme or a shared drawing.

If a deletion set has no such pair, its labels form a matching in K6, hence its size is at most three. There are exactly 15 such triples (perfect matchings of K6). Five of them are the old three-edge packets with one common omitted ground label. The other ten are the ten Petersen three-edge stars. These fifteen triples are distinct, and each is pairwise incompatible by the marked-pair criterion, so they exhaust the perfect matchings in the auxiliary labels.

Deleting a star isolates its center and leaves the Petersen vertex-deletion K3,3 subdivision. Deleting an omitted-label packet leaves a subdivided K4. To see the latter, take the omitted label to be 5. The remaining edges go between a ground pair containing 5 and a ground pair among {1,2,3,4}; the six latter vertices are bivalent, and suppression yields all six pairs between the four vertices containing 5. Thus the five packets are genuinely new minimal repairs, whereas the ten stars stay nonplanar. Every four distinct deletions necessarily work.

If each edge is independently deleted with probability p, the probability of planarity of the remainder is exactly
     
    1 − (1−p)^15 − 15p(1−p)^14 − 45p²(1−p)^13 − 10p³(1−p)^12.

The coefficients count the nonplanar sets at each size. Under uniformly random distinct deletions the first successful step has law
    
    P(step 2)=4/7, P(step 3)=37/91, P(step 4)=2/91.

Indeed after two losses the only failures are 30 adjacent pairs and 15 omitted-label pairs. Conditional on an adjacent pair, exactly one of the thirteen next choices still fails (the rest of that star). Conditional on an omitted-label pair, every next choice works, including the unique choice giving the subdivided K4. Equivalently the only four-step histories are the ten failed stars at step three, which have probability 10/binom(15,3)=2/91. The expected first successful step is 223/91.

All planar remainders here have explicit integral drawings independent of the general Kintali theorem: use the paired repair drawings when the set contains a legal pair, and use integer K4 followed by rational subdivisions and a common scaling for an omitted-label packet. This probability does not address whether one fixed drawing pays all these repairs.
