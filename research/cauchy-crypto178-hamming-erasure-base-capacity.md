# Crypto 000178: exact one-erasure base capacity of a Hamming cube

Read [README and the halving section](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000178-graph-isomorphism-n-log-n), including its five-guess reduction and neighbor-coordinate signatures. This concerns the actual automorphism group of a product grid, not general graph-isomorphism runtime.

## Ordinary marked basis

The Hamming graph H(d,q) has vertices [q]^d and edges joining words differing in one coordinate. Its automorphisms are coordinate permutations and independent alphabet permutations. To see this directly, move one vertex to zero; its neighbors split into the d coordinate cliques (singletons when q=2). Their permutations describe all possible action at distance one. Every other vertex is determined by distances to zero and those unit-coordinate neighbors, so no further stabilizer remains.

Take k named anchor vertices, arrange them as k rows of a d-column matrix. A column gives a partition of the k row names by equality of its symbols. The anchors determine the whole automorphism iff each column uses at least q−1 distinct symbols, and no two columns have the same equality partition. Indeed two unused symbols can be swapped invisibly; equal column partitions permit a coordinate swap with compatible symbol renamings. Conversely the column partitions fix every coordinate and at least q−1 fixed symbols force the remaining alphabet permutation to be the identity.

Hence the maximum d supported by k ordinary named anchors is S(k,q−1)+S(k,q), the sum of Stirling numbers of the second kind. The base size is the first k with this capacity ≥d. We allow named anchor lists, including repetition; the condition itself does not require repeated vertices.

## Exact one-erasure binary capacity

For q=2, equality partitions are words of length k modulo complement. A list of anchors remains determining after removal of any one named anchor iff distinct column classes have folded Hamming distance at least two, equivalently the selected antipodal pairs form an independent set of the folded k-cube.

For k≥2 the exact dimension capacity is

    D(k) = 2^(k−2)                                     if k even,
           2^(k−2) − binom(k−1,(k−1)/2)/2              if k odd.

Even k: choose all even-parity words modulo complement (complement preserves parity); this meets the bound because any independent set of the ordinary cube contains at most half its vertices, by pairing along one coordinate. Odd k: every antipodal pair has a unique even-parity representative. For representatives x,y, the absence of a folded edge requires dist(x,y)≤k−3 (even parity already rules out distance one); equivalently delete the last parity coordinate and require diameter ≤k−3 in the ordinary (k−1)-cube, since adding the parity bit increases odd distances by one. Apply [Kleitman's 1966 binary diameter theorem](https://doi.org/10.1016/S0021-9800(66)80027-3), which bounds a family of even diameter 2r by the radius-r Hamming ball. Here length k−1 and r=(k−3)/2. That ball, with parity bit appended and complements identified, also attains the bound. This proves the exact odd deficit, not merely an asymptotic coding bound.

For general q, removal of any named row must leave at least q−1 distinct symbols and all equality partitions distinct. In particular a column using exactly q−1 symbols needs each symbol twice. The precise intercolumn condition is distance at least two after optimizing over alphabet permutations. The natural upper bound S(k−1,q−1)+S(k−1,q) may fail; no general-q exact formula claimed. More than one erasure leads to the folded minimum-distance code problem.

Finite exact maximum-independent-set census on normalized binary representatives k=2..6 (k,D): [[2,1],[3,1],[4,4],[5,5],[6,16]]. The sequence begins 1,1,4,5,16,22,64,93; the last three values follow from the formula. The complete proof uses explicit product-group stabilizer and the cited classical theorem, not a proof of GI complexity.

## Archive and peer crosswalk

* [July rigid line metagraph as folded cube](https://github.com/eliottcassidy2000/math/commit/8e373952a59a81d1334814aafef25bf17d232b8d): actual complement-line tilings have that ambient folded graph. Our result supplies the exact size of a nonadjacent family there at raw dimension k and the same arithmetic for one-erasure coordinate bases. It does not identify the unlabeled ordinary metagraph with that cube.
* [Retained-anchor rook graph repairs](https://github.com/eliottcassidy2000/math/commit/9cb20dbb62d170234750ef4c5871b83f0705e760): the name and loss model are critical. Here we determine actual product automorphisms after marks are removed, not edge-connectivity of grounded observations.
* [Exact Gray-code cost of partial antipodal erosion banks](https://github.com/eliottcassidy2000/math/commit/a7a6443b0bf9f93a6265c60fbdc1148972bfea7e): complement identification has a physical marked meaning; this time the optimization is maximum independent antipodal classes, rather than path generator count.
* Peer [irregular equal-depth port probe rank](https://github.com/eliottcassidy2000/math/commit/1ba91d794dd0fba977de6e6f9424d9762a1c6262) distinguishes adaptive rank from literal cardinality. Our fixed one-erasure bank exhibits a different exact capacity: the odd central-binomial loss arises from complement parity even though the Hamming graph degree is unchanged.

No claim to improve the source GI runtime, solve Chan–Pak or construct the missing graph.
