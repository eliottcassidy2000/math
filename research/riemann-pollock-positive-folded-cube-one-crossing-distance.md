# Positive folded-shell paths need at most one outer crossing

Euler's [positive inner paths](euler-pollock-positive-inner-paths-reconnect-petersen.md) use the fact that in the monotone no-wrap chart the positive prime-mark subsets form a downset. Abstract that hypothesis: take any nonempty downset D among the subsets of an n=2r+1 element ground set of size ≤r. Standard edges in D add or remove one mark. Folded edges join disjoint r-subsets C,E in D (they are adjacent through the complement in the cube). These are the only edges: if a pair's ordinary Hamming distance isn't one, then its complement distance is one exactly when its ordinary distance is n−1=2r, forcing disjoint top-layer sets.

For A,B∈D the positive distance is exactly

    min( |A△B|, min_(C,E disjoint, |C|=|E|=r, C,E∈D)
                   [ |A△C| + 1 + |E△B| ] ).

Use ordered edges in the inner minimum; if there are none, ignore it. In particular, no shortest path needs two or more folded crossings.

Proof: Every ordinary Hamming geodesic can be realized in D by first removing marks down to the intersection, then adding to the destination. This supplies both upper bounds, including ordinary geodesics to and from the selected crossing. Conversely lift a folded path to the full n-cube: keep the current representative on ordinary moves, and switch to the complementary sheet at each folded crossing. Every lifted step flips one bit. If the number of crossings is even, the endpoint is B, so the length is ≥|A△B|. If it is odd, take the first crossing C→E. The prefix has no switches, hence is at least |A△C|. There are an even number of switches after E, so the suffix, lifted starting from E rather than its complement, again ends at B and has length ≥|E△B|. This lower-bounds the path by the corresponding term in the formula.

Thus a positivity cut can remove outer routes without causing complicated repeated-sheet routing: one ordinary intersection route plus the best permitted crossing exhausts the possibilities. For r=2, two different outer labels are either disjoint (one edge) or intersect (two steps through the intersection), recovering Euler's reconnection. At larger r the formula can detect when positivity removes every geodesic using the other sheet. The conclusion concerns one monotone Gaussian slice, not arbitrary positive FCC rotations or existence of a Pollock packet.
