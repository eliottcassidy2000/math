# Two disjoint backward arcs: exact Hamiltonian spectrum (rotation 43/223)
[000017 README](https://github.com/anthropics/crypto-notes/tree/main/notes/000017-index-of-encryption-and-complexity-notes) is an index, not a single theorem; its sorting and complexity theme inspires these independent ordered-tournament counts. No security construction, no claimed resolution of Chan–Pak.

Start with a transitive tournament in displayed order. Reverse two arcs with four distinct endpoints, each of span≥2 (not consecutive). Sort endpoints a<b<c<d. Let L=b−a−1, M=c−b−1, R=d−c−1 count internal unmarked gaps. Vertices external to [a,d] have fixed initial/final order and do not change H. Exact Hamiltonian path counts by pairing type:

Disjoint (a,b),(c,d): H=(1+2^L)(1+2^R).

Nested (a,d),(b,c):
 H=1+2^M+2^(L+R)(2^(M+2)−2+2·3^M).

Crossing (a,c),(b,d):
 H=1+2^(L+M+1)+2^(M+R+1)−[R=0]2^L−[L=0]2^R+2^(L+R+1)3^M.

These formulas hold across all n and explicit gap variables, not just modulo4.

## Proof by actual increasing runs
A path using no reversed edge is exactly increasing, allowed because neither reversal joins consecutive vertices.
A path using the single reverse j→i in an otherwise increasing tournament is two increasing runs separated by j→i. Every vertex strictly between i and j chooses either run independently, and those outside are forced. Hence one reversal alone has H=1+2^(j−i−1).

For disjoint intervals, any tour across the seam travels left to right; the product follows. For nested arcs consider exactly one reversed edge used. Outer used gives 2^(L+M+R+2) choices, but the unused inner forward arc must not occur consecutively inside a run. Its two endpoints must choose the same run, their M interior sites all choose the other run, and L+R outside gap sites are free: subtract 2·2^(L+R). Inner used gives 2^M; the two outer endpoints lie in opposite runs so they cannot form a forward edge within a run.
For crossing arcs, first used gives 2^(L+M+1) but the forbidden forward second arc can be consecutive exactly if R=0; then subtract 2^L (both endpoints in the second run and M sites forced first). Symmetric second used subtracts [L=0]2^R.

Both reversed arcs used: either order is possible in the nested/crossing cases. Three increasing runs have boundary endpoints pinned. Every unmarked point chooses independently from the runs whose start/end bounds contain it. There are 2 choices in each of L and R gaps, 3 in each of M central positions, and one outside. Neither forbidden forward edge can occur because the reversed endpoints are pinned to distinct runs. Thus 2^(L+R)3^M in each order. Summing the four cases proves the displayed spectrum.

## Distinct one-edit counts and a new near-boundary comparison
Labeled tournaments whose minimum number of reversed arcs from some linear order is exactly1 number d_n=n![(n−2)/3+(n−2)(n−3)/2], n≥3. Indeed single nonconsecutive reversal creates exactly j−i−1 cyclic triangles. For distance≥3 its reversed edge is uniquely their common edge, so base order unique. Span2 yields a single cyclic triangle with three possible restored orderings. Unmarked types count (n−2)(n−1)/2, one nontrivial SCC block of size3..n with transitive singleton placement outside. Its H=1+2^(block size−2). These are exact counts, not all tournaments.

For L=R=0 and M≥1, crossing and nested are strongly connected of order M+4 (their backward interval union spans the whole board; outside-free). Their counts differ by 2^M:
 H_cross=4·2^M+2·3^M−1; H_nested=5·2^M+2·3^M−1.
At M1, 13 and15, an exact adjacent odd pair. At M2, 33 and37. Thus the same four marked endpoints produce actual dyadic gaps atop a shared ternary term, not a number coincidence. This does not fill arbitrary odd target counts or provide the full conjecture.

Verified all 840 qualifying two-reversal orders and 120 single reversals through n10 against independent subset Hamiltonian DP.

Three archive roots:
[Sole short-gap backward path parity](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/chan-pak-sole-short-gap-backward-path-parity.md): full integer refinement for two disjoint backward arcs; we account for both boundary losses.
[Reversed apex seam strong gap family](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-path-jet-comparison/chan-pak-reversed-apex-seam-strong-gap-family.md): same increasing-run technique, different backward-edge carrier.
[Bit-reversed signed dyadic loops](https://github.com/eliottcassidy2000/abstract-structures/blob/main/frontier/chan-pak-bit-reversed-signed-dyadic-loop-bank.md): dyadic control versus physically positive counts; this is a direct positive realization.
Peer [transitive top Fourier support](https://github.com/eliottcassidy2000/math/commit/b5bf00cf281b68ea16b61ca3c980a9f074373b23) distinguishes matching-complement directions; here the actual matching of two reversed arcs admits exact H for its three interval geometries. The next open localized problem is ≥3 disjoint reversed arcs or overlapping endpoints.
