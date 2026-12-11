# All marked regular-tournament defect layers from one pending register

The [circular stability law](https://github.com/eliottcassidy2000/math/commit/377b9cffa4903e67bd672c128e029405e41f8264) assigns arc cost a=n-2l to a reversal at length l; at excess E the costs sum to nE. The [unit shell](https://github.com/eliottcassidy2000/math/commit/402058f03fc5252feef73b2d891aa9763dfeba8b) uses odd circular compositions. Here is a transfer valid for every shell, not a decomposition that assumes cycles are disjoint.

Relabel clock coordinates by multiplying by -2 modulo odd n. Every marked edge now runs clockwise a steps with a in {1,3,...,n-2}. At every cut of this directed circle count the edges crossing the cut; balance makes the number constant, and summing over the n cuts counts sum a=nE. Thus there are exactly E pending arrivals at every cut. Keep their remaining distances to arrival as an unordered multiset of E integers between 1 and n-2. At the next vertex:

1. Retire every 1 and decrement the others;
2. If k entries retired, insert any k distinct lengths from {1,3,...,n-2}. Give that transition weight u^k.

Only the newborn lengths must be distinct: they leave the same source and must not repeat an arc. Entries already pending can have equal destinations while coming from different sources. No lane identifiers or pairing of arriving edges with departing edges is required.

**Exact trace.** For matrix M indexed by these multisets, the polynomial in u for the marked E-layer, recording Hamming distance to the clock, is tr(M(u)^n). A marked balanced subgraph produces one periodic state history starting at the fixed cut. Conversely the multiset transition gives a unique set of lengths for the newborn arcs, by subtracting the retained multiset. These determine the full mark set. There are no phantom pending arcs, as every carried entry disappears in fewer than n steps. This proves the bijection with no overcount even when two cycles meet or a cycle winds twice. In particular fixed E is an exact polynomial-time slice: the matrix has binom(n+E-3,E) states and at most O_E(n^E) candidate successors per state. Converse, in the fixed linear frame, checks the answer by sending E to r^2-E and the arc count D to nr-D.

For E=2, the unweighted trace at n=3,5,...,21 is:

    0, 10, 140, 1197, 8250, 50960, 296819, 1674160, 9277510, 50917064.

The first three were also obtained by exhaustively checking all labeled regular tournaments. The extra layer is not a symmetric square of the Lucas count: for instance, choosing two unit defects among the six at n=5 would predict 15 rather than 10. The temporary arrival register is exactly what excludes a duplicated outgoing comparison and avoids counting a different decomposition of the same Eulerian mark set as a new tournament.
