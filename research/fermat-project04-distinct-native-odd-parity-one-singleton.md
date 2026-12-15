# Distinct peak-two native Newton banks with odd parity

This gives a direct odd-order realization (odd g and odd h, 5<=h<g) complementing [Shannon's simple circulant result](https://github.com/eliottcassidy2000/math/commit/fe9ffac2444b99e98c2ded5a7d87a1dddc32bf81). We use g names with equal native rank d, measurements on one or two named blocks, and require that every two different depth records differ at at least h reports. A maximally fine valuation-depth difference may be treated as a signed nonzero support: select a depth where at least one block contributes to exactly one histogram and assign each selected block its sign. An edge crossing that support or joining same signs detects the difference; so does a singleton on the support.

Put k=(h−1)/2, m=(g−1)/2. Take the cycle power with offsets ±1 through ±k and add the disjoint pairs {i,i+m} for 0<=i<m; the unmatched vertex is 2m. Add its singleton report. Each name has exactly h incidences, and no unordered pair repeats. The total rank is hgd, and the number of reports is (hg+1)/2; both are globally optimal in the peak-two model by testing differences on single names. The pairs added do not occur in the cycle power because m>k.

## Proper support

The cycle power is a connected abelian Cayley graph, neither a cycle (k>=2) nor the exceptional product K_2 square K_m of even order. The [super line connectivity theorem of Hamidoune and Tindell](https://epubs.siam.org/doi/10.1137/0403044) therefore gives edge connectivity 2k and says every minimum edge cut isolates a vertex. Hence any support with both shores of size at least two already has at least 2k+1 detected edges. For a singleton shore at a matched vertex, the new matching edge crosses. If the isolated shore is the unmatched vertex, its singleton detects whenever that vertex is in the support. Otherwise all other vertices are in the support, and three consecutive vertices avoiding the missing vertex form a triangle; one of its edges has equal signs, supplying the additional detection.

## Full support

The singleton detects. In the g cyclic triangles on three consecutive names, every triangle requires a same-sign edge and each edge occurs in at most two triangles. If g>=2h−3, there are at least ceil(g/2)+1>=h detections. Otherwise odd parity gives h+2<=g<=2h−5. At most floor(g^2/4) pair reports cross a sign split. Including the singleton gives at least
`(hg+1)/2 − floor(g^2/4) = hg/2−g^2/4+3/4`.
This concave function reaches its interval minimum at an endpoint; the two endpoint values are (h^2−1)/4 and (5h−11)/2, both at least h. This completes the distance proof.

## Distinct-address saturation

For h=g the complete pair bank plus every singleton attains distance g: any support of size s>=1 already has s(g−s)+s>=g detected reports before counting any same-sign edges. Rank is g^2 d and all g(g+1)/2 distinct addresses are necessary since each name must occur in g reports. No bank of distinct single and pair addresses can have h>g. Euler's [address tradeoff](https://github.com/eliottcassidy2000/math/commit/dbb37b60f17aee8384fcac3a90469ef8643844bf) uses another odd-order realization; here the added near-antipodal matching itself can be split into endpoint singletons with no decrease in distance. The case h=3 at odd g is not decided here. These are local native comparison banks, not a new Lean build, shtuka construction, or prime theorem.
