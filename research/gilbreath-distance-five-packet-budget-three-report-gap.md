# Distance five leaves a three-report gap across the Gilbreath packet panel

For the fixed reference frontiers of the [exact distance-three calculation](https://github.com/eliottcassidy2000/math/blob/06db30412dc1d24499ea1bee18161ca407cc50a6/research/gauss-gilbreath-two-erasure-linear-packets-exact.md), the distance-five optimum is **51,253–51,256 XOR reports**. This protects against four flagged omissions, or two wrong unflagged reports, at each cut. Only **cuts 13 and 15** remain open: their respective intervals are 12–13 and 15–17. The other 8,190 cuts are exact, including the four empty ones. No statement about physical read count, cross-cut packets, or actual infinite prime gaps is implied.

## The small-cut part is exact

On the [22 cuts with distance-three cost four](https://github.com/eliottcassidy2000/math/blob/32e3691a0b51f811d54c8c936bfa381790fd92e5/research/euler-gilbreath-distance-five-circuit-test.md), assign a basis of the mask span to the seven target words. One can work in the quotient of F₂⁷ by the all-ones vector: a projected input is valid precisely when its one-hot XOR has weight one or six. Enumerating assignments up to a permutation of newly used target words gives **only cut 3362 at cost six**. The other 21 take seven by the doubled-four construction with one report omitted.

The triangle-free cut 6097 likewise costs seven. A seven-column assignment exists; six would require mapping into the seven-word circuit. That target itself maps into the old five-word circuit by sending three members to the same target and the other four to different targets. This respects the unique sum relation and would give the already excluded four reports at distance three. The four other sparse exceptional cuts 25, 2081, 5498 and 5843 each cost nine.

A short counting proof handles cut 25 even without a large symmetry search. Its 48 bad masks have 28 triangles. With eight distance-five reports, each triangle must pay at least 16 ones (the three weights sum to an even number), so every report must see a nonzero on every triangle. Enumerating the (2^{16}) single functionals says no such report hits more than 29 of the 48 masks. Eight reports then have at most 232 incidences, below the required 240. The same count gives a shorter distance-three lower proof there: five reports provide at most 145 incidences, but two disjoint triangles force at least 146. For cuts 5498 and 5843 no single functional hits all triangles, ruling out eight at distance five. An exact symmetry search rules out eight at 2081 and exhibits nine at all four cuts.

## Linear code bounds where a whole subspace is rejected

A d-dimensional rejected subspace requires a binary linear dimension-d code of distance five. The elementary residual-code inequality gives the familiar length floor 5+3+2+1+…: on the support of a minimum word of weight w, puncturing away those w columns removes just that one dimension and leaves minimum distance at least ceil(w/2). For dimensions 3 and 4 the floors 10 and 11 are attained. Use the seven nonzero three-bit columns plus three basis columns in the first case; in the second take the 15 nonzero four-bit columns and remove four including x,y,x+y. The deleted triple cannot all evaluate to 1, so an original weight-eight word loses at most three ones.

**Dimension five needs 13, not 12.** If a length-12 code has minimum weight ≥6, the residual dimension-four code of length ≤6 and distance ≥3 violates the Hamming radius-one bound. Otherwise residualize at a weight-five word. The residual is the perfect [7,4,3] Hamming code, whose seven weight-three words are the lines of the Fano plane and whose only weight-seven word is the all-ones word. The first five coordinates, modulo the all-ones vector on those coordinates, induce a linear map from this Hamming code to F₂⁵/⟨11111⟩. Each weight-three word must map to the class of an unordered pair of positions (both complementary lifts must have weight at least two). The kernel is either zero or consists of zero and the weight-seven word, since a word of residual weight ≤4 cannot map to class zero. In the latter case the seven images form all nonzero points of a 3-space; its pair representatives must be pairwise intersecting, which is impossible for seven edges of K₅. In the injective case they are seven edges with no triangle: two Fano lines add to a weight-four word, so their sum cannot be another image of a line. Seven triangle-free edges in K₅ are impossible by Mantel's bound. This excludes length 12.

**Dimension seven needs 15, not 14.** A residual code at a minimum word in length 14 would have dimension six, length at most nine, distance at least three; even length nine violates the Hamming radius-one bound. The upper codes of lengths 13 and 15 are the degree-<5 and degree-<7 multiples of the binary polynomial with mask 465. All nonzero weights are verified in the replay. For eight inputs, use the length-15 code on the first seven, add mask 11 for the eighth and append two copies of that eighth bit in fresh coordinates. The finite weight check certifies length 17 and distance five.

## Totals and the two open cases

| Cuts | Lower reports | Upper reports |
|---:|---:|---:|
| 4 | 0 | 0 |
| 5,047 | 5 | 5 |
| 1 | 6 | 6 |
| 22 | 7 | 7 |
| 2,696 | 8 | 8 |
| 4 | 9 | 9 |
| 373 | 10 | 10 |
| 32 | 11 | 11 |
| 10 | 13 | 13 |
| 1 | 15 | 15 |
| cut 13 | 12 | 13 |
| cut 15 | 15 | 17 |

At cut 13 the exact 11-column search fails (1,909 nodes) and the five-input construction gives 13. At cut 15 the named seven-dimensional rejected flat in the exact distance-three proof gives the length-15 lower bound, and the eight-input construction gives 17. The [replay](https://github.com/eliottcassidy2000/math/blob/0129427edcc82b9e770def9e8b0e36cca175c156/04-computation/gilbreath-linear-packets-distance-five.js) checks the circuit census, code weights, named flats, finite assignments and summed budgets. The known clean-optimal packets are the linear input channels when applying the small code constructions.

Archive links: [K₅/Petersen graph dictionary](https://github.com/eliottcassidy2000/math/commit/c275ecc75826257b8c213ef6e4a1d746eff3e265) keeps actual edges rather than only a numerical echo; [triangle-based nonlinear read separation](https://github.com/eliottcassidy2000/math/blob/65bc665031a23c2c553de19b497667c9e23f86f0b6/research/gilbreath-four-physical-bits-optimal-linear-packet.md) prices simultaneous pair requirements; [the earlier two-erasure census](https://github.com/eliottcassidy2000/math/blob/9fa52d2a290b7e2cdedc46585da438a6be00dfca/research/gilbreath-two-erasure-packet-census.md) distinguishes subspace certificates from an arbitrary ambient code. This is a finite output budget with supplied data, not a proof of the infinite wall.
