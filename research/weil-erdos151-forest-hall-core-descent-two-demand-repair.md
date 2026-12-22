# Forest seed Hall-core descent and two-demand internal repair

2026-12-22. An algorithmic refinement of the [seeded block SDR theorem](https://github.com/eliottcassidy2000/math/commit/2819265821dd7caaa9c2b45c56c88885ff20a21c) and [Shannon's fused Hall receiver](https://github.com/eliottcassidy2000/math/commit/7e3a555c94dcbc7d1d32ca67710bdc478db25f9d). **Proved** localization and two-demand repair. A finite sampled experiment is reported separately. The unrestricted #151 conjecture remains open.

## 1. Allow internal self-anchors

Take any forest seed S⊆G, with its connected components as blocks. Demands are originally maximal nontrivial cliques that are unhit by S; one may postpone every clique with a private pair (a pair lying in no other maximal clique). The postponed edge can be added if its clique is still unhit: any triangle formed by it would already have its other two edges within that same clique, contradiction.

Every unhit original maximal clique C wholly inside one forest component has a safe internal chord (one whose endpoints have no common seed neighbor). Otherwise every two vertices in C are at distance two in the tree. They must share one common neighbor z: take two vertices x,y and their unique middle z; any third vertex at distance two from both x,y necessarily is another neighbor of z. The same statement for |C|=2 is immediate. Then z∉C extends C to a larger clique in G, contradiction.

Consequently we may give **every** unhit clique an eligible slot at **each** block it meets, even if it is wholly internal. If block Hall holds, match demands injectively to blocks. A wholly internal matched demand selects one safe chord and becomes a sink instead of emitting outside. The selected internal chords lie in distinct blocks, so the enlarged seed is triangle-free. The remaining matched crossing demands are handled by the previous marked two-/three-cycle theorem. This self-anchor extension also applies to any triangle-free seed with a safe chord for each wholly internal demand.

## 2. A canonical deficient core controls ALL deficient families

For a demand set X let f(X)=|X|−|N(X)|, where N is the set of its eligible blocks. Let δ=max_X f(X). The set function f is supermodular. Therefore its maximizers are closed under union and intersection. For δ>0 let K be the unique inclusion-minimal maximum-deficiency family, obtained by intersecting all maximizers.

K can be found by one maximum matching: from every unmatched demand, follow alternating paths to slots and then their matched demands. The reachable demand set U has f(U)=δ, since every reachable slot is matched (otherwise there is an augmenting path), and its mate is also reachable. Conversely every maximum-deficiency family contains all δ unmatched demands and contains the mate of each slot it touches: otherwise its neighborhood would have more members than its matched-demand count. Hence U=K.

For **any** demand family X, supermodularity gives
    δ+f(X) ≤ f(K∪X)+f(K∩X) ≤ δ+f(K∩X).
Thus f(X)≤f(K∩X). This is the key localization: fixing the deficient subsets of K fixes every Hall deficit. In particular, deleting all demands in K leaves a Hall bank, even though there may have been many other deficient families.

## 3. Greedy merging never increases deficiency

As long as K contains a clique meeting two current forest components, choose any host edge uv inside that clique crossing components. Add it to S and merge its two components A,B. Delete every demand hit by uv. The seed remains a forest. For each surviving X the exact new deficiency is
    f_new(X)=f_old(X)+[A and B both belong to N_old(X)].
At least one demand of K was deleted, so no surviving X is an old maximum-deficiency family. Therefore f_old(X)≤δ−1 and δ_new≤δ.

This gives a terminating descent algorithm (at most n−1 forest merges). For δ>0 the remaining core either has a crossing demand to merge, or is wholly internal. In the latter case, K splits into groups K_B, each consisting of ALL remaining internal demands in its affected block B and each of size at least two. Indeed adding a missing demand with sole neighbor B increases f(K), impossible. Removing a lone demand and its no-longer-used block would leave f(K) unchanged, contradicting minimality. Moreover δ=Σ_B(|K_B|−1).

If we can extend the seed triangle-freely inside each of these blocks and hit K_B, all remaining demands satisfy Hall by §2. Other blocks still have their forest seed; the affected blocks have no remaining wholly internal demand, and crossing demands use the marked-cycle theorem. Thus the only residual burden produced by this greedy descent is a collection of ordinary INTERNAL clique-hitting subproblems, not external overlap competition. No claim that these are always small.

## 4. Any TWO unhit original maximal cliques admit simultaneous safe chords in a forest

This is unconditional on the size of the tree and on the cliques' overlaps.

For C,D let E_C,E_D be their safe chord sets (nonempty by the distance-two/common-neighbor argument above, which also works if a clique spans different forest components: such a cross-component pair is automatically safe). Two distinct individually safe chords are incompatible exactly when they have a common endpoint and their other endpoints are adjacent in S. A common chord is already a simultaneous solution.

Assume every pair in E_C×E_D is incompatible. Pick uv∈E_C. Every edge of E_D must contain u or v. D cannot contain both, since uv would be a shared safe chord. Relabel to make u∈D, v∉D; all E_D edges have form uw with w adjacent to v in S. If there are two distinct such vertices w1,w2, then every other vertex of D\{u} is at seed distance two from both w1,w2 (no safe chord there). The unique path w1−v−w2 forces every such vertex to be a neighbor of v. Thus v joins all of D\{u} in S and joins u by the host edge uv, extending D, impossible. Hence |E_D|=1. Interchange C,D to get |E_C|=1.

Write the singleton chords uv and uw, with vw∈S. C,D each have at least three vertices: otherwise the host triangle uvw extends the corresponding original maximal edge. Since uv is the only safe chord of C, any third vertex in C has seed distance two to u and v; hence u and v lie in the same parity class of one tree. Similarly u and w lie in that same parity class. But vw∈S joins opposite parity classes. Contradiction.

This proves the simultaneous two-chord result. In particular, if every terminal Hall-core block has exactly two demands, the greedy algorithm always constructs a full triangle-free selector after this internal repair. It also proves a general two-demand extension lemma for any forest subgraph of a host.

## 5. Deterministic finite tests, not a universal cutoff

On 30,000 sampled eight-vertex hosts (six edge-density settings, private-pair demands omitted), 606 initially failed the singleton-block Hall test; all reached deficiency zero under greedy forest merges. On 10,000 hosts at each order 9,…,14 with another deterministic density mixture (ten settings), the initial deficiencies occurred in counts 394,807,1489,2333,3446,4495 respectively. All but five reached zero by merges alone. The two n=13 residuals had one internal core block of size two demands. At n=14 the three residuals had one internal core block of size three, two, two demands respectively. Thus four of five are closed by §4; exact internal chord search closes the fifth as well. All sampled cases are therefore certified by the new algorithm plus the tiny internal search. The worst initial Hall deficiency was 58, not just a nearly-balanced setting. These are sampled host graphs, not an exhaustive all-order classification.

For a further sanity check, 39,210 pairs of unhit maximal cliques in 30,000 sampled ten-vertex graphs with random forest seeds passed exact two-chord search; all 22,812 triples tested passed as well. The triple result is not asserted universal. The next mathematical target is the exact three-demand internal extension theorem or an explicit counterexample, and then applying the core descent to physical partially pinched block geometry.

## Three distinct archive transfers

- [October graceful/square-sum exchanges](https://github.com/eliottcassidy2000/math/blob/71d49567350d17d3d1a8952a51aaf4c722ebf5da/05-knowledge/results/graceful_square_exchange_20261019.md): the acyclic upper-tail completion grows the forest via one crossing edge between components, not by an arbitrary label move. Our Hall core tells which forest merge has controlled deficit.
- [October P11 doubly regular tournament Hall stress](https://github.com/eliottcassidy2000/math/blob/71d49567350d17d3d1a8952a51aaf4c722ebf5da/05-knowledge/results/session54_reframed_numerology_20261025/p11-stress/README.md): retain the actual deficient row set and neighbor set instead of a scalar blocker count. Here max-deficiency supermodularity identifies the single minimal core from alternating reachability.
- [October shared attachment lattices / cyclic Helly](https://github.com/eliottcassidy2000/math/blob/71d49567350d17d3d1a8952a51aaf4c722ebf5da/05-knowledge/results/attachment_lattices_square_sum_20261023/README.md): pairwise compatibility lifts to common chart only in the correct carrier. Here pairwise tree distance-two forces one common center; replacing trees by arbitrary triangle-free seeds would miss the six-cycle counterpattern.

This result complements the actual partial-pinch bounded-radius geometry (such as [Fermat's antipodal private corners](https://github.com/eliottcassidy2000/math/commit/4e67ba3fbea16fa1affb52ce508f4235afcb54da)) by replacing a global Hall check with an adaptive forest contraction and a precise local internal burden. It does not yet construct the necessary seed/partition for every degree-nine host or settle unrestricted #151.
