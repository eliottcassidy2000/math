# The 90-site Moore equality word fixes a joint outside walk spectrum

Assume a degree-57 Moore graph and a 90-site equality word in the [mod-five support bound](https://github.com/eliottcassidy2000/math/blob/31352c05c52490e8bc0c0c033344ddd4ad890c00/research/moore57-mod-five-eigenword-support-at-least-ninety.md). The two 45-site signs each induce disjoint cycles of length at least five. The [single-sign five-packet Grams](https://github.com/eliottcassidy2000/math/blob/b5e18a762bf5725b0e0972831d57a312e0722dec/research/moore57-support90-packet-gram-local-cycle-fingerprints.md) admit a simultaneous comparison on the same 3,160 outside sites.

Write A in blocks (C,L; Lᵀ,H), where C is the support-cycle adjacency, L the incidence from supported to outside vertices, and H the outside induced adjacency. Write L+ and L− for the two signed row banks. The outside sites are the 2,025 two-packets (one supported neighbor of each sign), 180 five-packets (all one sign), and 955 zero-packets. In particular
```
L+L−ᵀ = J.
```
Each entry is not just a total agreement: its common neighbor is the unique two-packet with that named pair of endpoints.

## Cross-sign walk counts

For every k≥0,
```
L+ H^k L−ᵀ = c_k J,
c_0 = 1, c_1 = 52, c_2 = 2839,
c_(k+3) = 51c_(k+2) + 243c_(k+1) + 243c_k.
```
Thus every pair of supported vertices of opposite sign has exactly 52 paths of length three whose two interior vertices are outside. The formula at larger k counts walks, not necessarily simple paths.

To see this directly, from A²+A=56I+J the off-diagonal equation is
```
H Lᵀ = J − Lᵀ(C+I).
```
Since C is 2-regular on both signs, this sends each centered signed row space of Lᵀ to itself. The two centered images are orthogonal because L+L−ᵀ=J, and both are orthogonal to the constant directions in the two banks. So every cross-sign walk matrix is constant. Write d±=L±ᵀ1 and d=d++d−. Then H1=57·1−d and H d±=45·1−3d±, and hence the polynomial annihilating H on span(1,d+,d−) is (T+3)(T²−54T−81). The first values follow from L+1=55·1, L+d+=95·1, and L+d−=45·1. The last two evaluations count respectively ten five-packets and 45 two-packets incident to each supported positive vertex, and just the 45 two-packets on the opposite side.

For a named test using only the mixed grid and the packet cross-edges, let R± be the restriction of L± to the two-packets, N± its restriction to its own five-packets, B the adjacency from positive to negative five-packets, and H_T the adjacency among two-packets. Then
```
R+ H_T R−ᵀ = 32J + N+ B N−ᵀ.
```
Indeed, for a positive five-packet and a negative support vertex the only possible common neighbors are two-packets or negative five-packets. Thus if X is adjacency from the positive five-packets to the two-packets, X R−ᵀ + B N−ᵀ=J. Apply this and its opposite-sign version when decomposing the 52 outside paths into which packet banks their two interior vertices use. The mixed terms each cost 10J−N+B N−ᵀ; the direct five-packet term contributes N+B N−ᵀ. This gives the displayed exact row-by-column margin, rather than an independent Gram bound on either sign.

## Full outside spectrum

Let the combined cycle lengths on the two signs be ℓ_i. The characteristic polynomial of H is
```
(T−7)^1639 (T+8)^1430 (T²−54T−81)
                 × product over all i,j of (T + 1 + 2 cos(2πj/ℓ_i)),
                    j=0,...,ℓ_i−1; divide the entire expression by (T+3).
```
This determines the combined cycle census and, for example, the rational nullity of H is twice the number of support cycles with length a multiple of 3. The census cannot distinguish the assignment of those cycles to the two signs.

For the proof, the other support block equation is LLᵀ=56I−C−C²+J. This is positive definite on the sum-zero space, since every eigenvalue c of the cycle adjacency is in [−2,2] and 56−c−c²>0 there. Thus Lᵀ embeds the 89-dimensional centered support space into the outside space, and intertwines its C-action with −1−C under H. This image is orthogonal to both 1 and d, using L1=55·1 and LLᵀ1=140·1. The two-dimensional span of 1,d is independent (not every outside vertex has the same number of support neighbors), and gives the two roots of T²−54T−81. The centered support image removes one copy of c=2 from C. This explains all the displayed cosine factors except one T+3, which is removed at this intermediate step.

On the orthogonal complement, of dimension 3069, both L and the all-ones matrix vanish. The outside block equation H²+H=56I+J−LᵀL therefore gives eigenvalues 7 and −8. To get their multiplicities, the partial trace just found is 54−87=−33, so the complement trace is 33. In particular it contributes 1639 copies of 7 and **1430** copies of −8. The displayed division accounts for the missing constant mode; the resulting polynomial has degree 3160.

To recover the combined length census from the spectrum, remove the two large multiplicity factors and the quadratic and restore the one removed constant factor. For each j≥5, the cycle eigenvalue 2cos(2π/j) records twice the number of cycles with length a multiple of j. Descending from j=45 recovers the multiplicities. In a triangle-free graph every closed walk of length five is a five-cycle counted ten times. As a further integer check, the outside induced graph therefore has exactly 50,539,350−c₅ five-cycles, where c₅ counts the five-cycles within the two signed support banks. For this evaluation use tr(C⁰,…,C⁵)=(90,0,180,0,540,10c₅) and the fifth power-sum 524709414 for the quadratic roots.

The overlap across signs is genuinely joint: the named pair in a two-packet is analogous to the [named common Petersens](https://github.com/eliottcassidy2000/math/blob/215959828ed9d954244bd4605cf939e975c7b000/research/paley-nine-joint-petersen-seams-and-fus-matching-chart.md), whereas the two independent packet Gram spectra alone give no row-by-column test. All assertions are conditional on an equality word and do not exclude one.
