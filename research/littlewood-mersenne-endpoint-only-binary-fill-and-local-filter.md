# Binary Mersenne fills can be certified at endpoints only

For an odd Mersenne clock N=2^m−1 with an arbitrary set of missing pairs, first apply the [endpoint parity and odd phase test](./littlewood-mersenne-marked-pair-syndrome-and-three-faults.md). Assume this gives a unique signed integral fill, with layer totals strictly between 0 and N. The [pairwise energy test](./erdos-mersenne-binary-fill-exact-pairwise-energy.md) detects nonbinary coefficients using overlaps. There is also an exact test reading only the endpoint events, without sampling interval interiors.

At physical vertex v and layer i let b_i(v) be the number of missing pairs starting at v minus the number ending at v, using the clock's positive step directions. Each b_i is −1, 0 or +1. Rotate the labels to begin with k, and put

    S_k(v) = Σ_(j=0)^(m−1) (−1)^j b_(k+j)(v).

In this rotated inverse the signed coefficient jumps by −S_k(v)/2 immediately after the vertex v, when physical vertices are ordered by the rotated clock coordinate 2^(−k)v mod N. In fact the return matrix is 2I+J; taking the forward difference cancels both the constant J term and the all-pairs baseline. A missing pair contributes its signed interval (start,end]; the forward difference is +1 at its start and −1 at its end before applying the minus sign of the demand. Multiplying physical units back in just changes the sort key; for a clock with initial unit a, use (a·2^k)^(-1)v mod N.

Consequently the fill is binary if and only if in every rotated order all nonzero events are ±2 and their signs alternate cyclically. Necessity is just the sequence of jumps of a 0/1 word. Conversely alternating unit jumps make each nonconstant integral coefficient row take two consecutive integer values. Its total strictly between 0 and N forces those values to be 0 and 1. A constant integral row under that total hypothesis is impossible. The test requires only at most twice as many physical vertices as missing pairs, even when the clock itself is far larger.

## Exact local prefilter, before ordering the vertices

The requirement |S_k(v)|≤2 for every k is independent of physical sorting and can be checked at one vertex. Endpoint parity makes the support of b at that vertex even. **For any prescribed support of size 2r>0, exactly 2^(r+1) of its 2^(2r) sign patterns pass this local filter.** An empty support always passes. At five layers, four net endpoint events pass for eight of the sixteen signs; at seven layers, six events pass for sixteen of sixty-four signs. A layer with one incoming and one outgoing missing pair has net zero and does not contribute to this support size.

For the count, put y_k=S_k/2; these are integers and y_(k+1)=b_k−y_k because m is odd. Write z_k=(−1)^k y_k. Then z_(k+1)−z_k=(−1)^(k+1)b_k and z_m=−z_0. Local admissibility means the walk stays in {−1,0,1}; delete its zero steps. From z_0=0, every successive pair of steps must cancel, giving 2^r signs. From z_0=1, the first and last steps must both be −1 and the 2r−2 inner steps pair off, giving 2^(r−1); z_0=−1 doubles that part. The endpoint relation makes z_0 unique for a proposed step word, so these counts are disjoint. Exhaustive ternary enumeration through nine layers agreed with this law.

For the 31-site named-reserve search this gives a cheap rejection for a placement with four nonzero layer signs at one vertex, followed by the exact alternating-event check after the signed lift. The local filter alone does not certify positivity, and no 140-progression placement is asserted here.
