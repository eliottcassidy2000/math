# Tournament cut-switching: exact local cyclicity distance and hidden zero-net-change switches

Rotation 62/223, 036; conceptual source is local predicates on named positions, not cryptographic construction/analysis. This note concerns only finite tournament triangles.

**Theorem.** Split vertices into shores S,U of sizes a,b>0. Reverse all crossing arcs. Let M be the a×b orientation matrix, with M_ij=1 iff S_i→U_j; let r_i and c_j denote its row/column sums. If D is the number of named triples whose cyclic/transitive type changes, and Δ is the new number of cyclic triples minus the old number, then

D = Σ_i r_i(b−r_i)+Σ_j c_j(a−c_j),

Δ = Σ_{i<k} σ_ik(r_i−r_k)+Σ_{j<l} τ_jl(c_l−c_j),

where σ_ik and τ_jl equal +1 for the forward internal edge, −1 otherwise.

Proof: a changed triple has two vertices on one shore. It changes cyclicity iff those two crossing arcs differ in the corresponding matrix row/column. For i<k in S with i→k, a column (0,1) gives a cyclic triple before switching, (1,0) after. Their difference is r_i−r_k. Reversing the internal arc negates its contribution. Symmetry on U gives c_l−c_j. All other triples unchanged.

## Exact bounds and separation
D is the edge boundary of the ones in the rook graph K_a □ K_b. For a,b positive, D=0 iff M constant. Otherwise n−2≤D≤a floor(b²/4)+b floor(a²/4), n=a+b. Lower bound: if a row and column are mixed they contribute ≥b−1 and ≥a−1. If only mixed rows, all columns constant and all rows identical, giving at least a(b−1)≥a+b−2 (when b≥2; a=1 is included). The other case is symmetric. One exceptional entry attains the lower bound; alternating checkerboard attains upper bound. Thus strong tournaments have distance at least n−2 under any nontrivial cut-switch.

For fixed M and independent fair internal arcs, E Δ=0 and Var Δ=aΣ r_i²+bΣ c_j²−2k² with k=Σr=Σc. Consequently Δ is identically zero for every internal orientation iff both shores have constant sums. Such a board exists precisely when 0≤k≤ab and lcm(a,b) divides k: necessity by counting; sufficient via cyclic shifts of length-b consecutive blocks of r=k/a ones, starting at ir mod b, distributing the total ar entries equally over the columns. In particular both shores even: checkerboard changes the maximum possible number of named triangle bits, *yet the total number of cyclic triples cannot change* regardless of interior orientations. At a=b=4 this gives D=32 with Δ=0, among the 48 triples crossing the cut. The values 32 and the archived 64 tilings are numerical echoes only; the 4×4 cross matrix has 16 entries.

For independent fair crossing arcs, D is a sum of pairwise independent disagreement indicators of adjacent rook vertices; E D=ab(n−2)/4, Var D=ab(n−2)/8. Two distinct parity checks share at most one bit and have independent outcomes. Large variance in Δ conditional on the board is not the same as D.

## Replay
Enumerated all labeled tournaments through n=6 and all cuts choosing the side not containing last vertex: 1,031,642 cases. For each compute cyclicity directly before and after switching and verify both equations and extrema bounds. Reproducible loops: for mask in 0..2^binom(n,2)−1 fill upper triangle; for t in 1..2^(n−1)−1 flip exactly arcs with endpoints on opposite t sides; evaluate each triple by checking A_ij=A_jk=A_ki. No probabilistic claims about prime sequences or general reconstruction.

## Archived bridges
- [Bisection clone parity syndrome](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/bisection-clones-and-triangle-parity-syndromes.md): same scalar cancellation versus physical local support distinction.
- [Chowla cube switching code](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/chowla-cube-switching-code-noisy-orientation-pins.md): cuts can be invisible to a different cube tensor; our read is the named cyclicity bit.
- [Circular order and Möbius cut obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/circular-order-fixed-triangles-and-mobius-cut-obstruction.md): comparing local face labels versus global quotient; complete triple bank here detects every nonuniform switching cut.
- Peer signed Vandermonde constraints: [joint rather than scalar certificate](https://github.com/eliottcassidy2000/math/commit/f06ea3825d3e43550a1368abf7c286dce32c0900). The analogous caveat is that a vanishing total is no proof of unchanged named information.

A next open step: identify the smallest fixed selected triangle family guaranteeing detection of every nonuniform switch for a restricted tournament class. This does not prove Chan–Pak or Erdős #151.
