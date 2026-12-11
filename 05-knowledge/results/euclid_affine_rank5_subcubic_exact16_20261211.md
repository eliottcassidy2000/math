# Exactly 16 marks for a full affine rank-five induced-circuit bank

The diamond ring is optimal even among noncubic simple subcubic graphs, when all 16 affine reads are required. This closes the 12–16 range for the full affine model. It does not settle the different problem of just 13 specified reads in a subcubic host.

Use the mixed-junction lower bound in [the previous result](https://github.com/eliottcassidy2000/math/commit/5d6fb37fa4a2fda4091deface00f740237f29e44): a full rank-five bank has at least four used degree-two and at least eight used degree-three vertices. Its used graph is connected automatically: closure under triple sums forbids two distinct reads in one component and a read in another, and also forbids three reads in different components. Thus a host with <16 vertices must have 8 or 10 cubic marks. Suppressing used degree-two chains yields a connected bridgeless cubic multigraph. There can be no loop, since its vertex would have one remaining edge, a bridge.

[Exact enumerator](https://github.com/eliottcassidy2000/math/commit/4c1efddbfa3a082b9c854d0d8dff8ad30ba99200): generate all upper-triangular integer adjacency matrices of cubic multigraphs, fixing the first row up to permutation to one of (1,1,1), (2,1), (3). Discard disconnected or bridged graphs. Use the fundamental cycle basis to enumerate every affine 4-flat not containing zero in the binary cycle space of dimension 5 or 6. Require each of the 16 vectors to be a single circuit, and their union to use every abstract edge.

For a selected bank, an abstract edge requires subdivision if some chosen circuit contains both endpoints without traversing it; otherwise that edge is a possible direct edge. Each parallel bundle can leave at most one such possible edge unsubdivided. This yields the exact minimum number of subdivisions for that bank: subdivide each remaining edge once with a new distinct vertex. Degree-two paths cannot introduce unintended chords in this construction because any internal vertex on a circuit forces traversal of the whole path.

| Cubic marks | Labeled candidates before connectivity and bridge tests | Passing bank-core pairs | Minimum subdivisions |
|---:|---:|---:|---:|
| 8 | 5,638 | 2,118 | 8 |
| 10 | 1,471,130 | 8,815,320 | 8 |

Thus 8 cubic marks need 16 total, and 10 need at least 18. The diamond ring meets 16; this is not a uniqueness result without the compulsory assumption.

An independently checked non-diamond 16-mark witness (six, not eight, compulsory cubic marks): ordered core edges `01 02 03 17 17 23 26 36 45 45 47 56`; bitmask cycle basis `24 38 198 768 3403`, chart coefficient masks 16–31; subdivide the zero-based edge indices `1 2 3 4 6 7 8 9`. Direct physical reconstruction verified all 16 were connected induced circuits and all vertices lie in the used graph.
