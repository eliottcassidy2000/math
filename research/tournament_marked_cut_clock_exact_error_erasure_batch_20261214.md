# Sharp one-batch error correction on the marked cut clock

The [cyclic cut atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/ae0f750e1fd1e5ebaeaec413ddb167507155f658) identifies the remaining matrix ambiguity with m cyclically ordered cut states. Each nonconstant legal cell toggles at precisely two different boundaries, and every boundary pair is available as an actual matrix entry. Suppose answers to a single chosen batch may contain at most s bit errors and e erasures; erasure locations are revealed. Allow repeated requests with an error charged per answer. For m≥2 the exact number of requests is
\[
\left\lceil \frac{m(2s+e+1)}2\right\rceil.
\]
It is zero for m=1. If \(2s+e+1\le m-1\), the optimum can use a different boundary pair on every query, hence distinct actual cells. This concerns the reduced marked fiber, not the initial cost of obtaining the uniform traces and one matching.

## A reliability query is a chord cut

Draw the m boundaries on a circle. Turn each queried cell into the edge between its two toggle boundaries, retaining multiplicities if asked more than once. The Hamming distance between the answers at two cut states is the number of edges crossing the contiguous boundary interval between them: the bit toggles an odd number of times precisely when exactly one of its edge endpoints is inside the interval. Correcting s substitutions and e erasures is equivalent to minimum Hamming distance at least \(D=2s+e+1\). For necessity, if distance ≤2s+e, erase at most e differing coordinates and split the remaining differences between the two states to create an ambiguous reply. For sufficiency, after erasing at most e positions the distance is still ≥2s+1. The shortest intervals isolate single boundaries, so every boundary must have degree at least D. Summing degrees gives the lower bound.

For general D, every spanning cycle on the boundary vertices contributes at least two across each cut. Take floor(D/2) copies of one cycle. If D is odd add the atlas half-turn construction: for even m pair opposite boundaries; for odd m start with a half-turn matching on m+1 boundaries and merge two adjacent boundaries (equivalently omit the cut state between them). This last bank has ceil(m/2) edges and contributes at least one across every nonempty proper contiguous interval, as omitting a cut state does not merge answer words. The total has exactly ceil(mD/2) edges. For m=2 the spanning cycle consists of two copies of the one boundary pair, and the same proof works.

## No repeats at feasible simple-graph distance

For \(D\le m-1\), replace the repeated cycles by the simple circular step families \(h=1,\ldots,\lfloor D/2\rfloor\), joining every boundary i to i+h modulo m. Every such family has m distinct edges because h<m/2. For a contiguous interval of size \(\ell\le m/2\) there are exactly \(2\min(h,\ell)\) crossing edges of step h (use its two edges, and \(h+\ell\le m\)); use the complementary interval for larger \(\ell\). Thus each family still contributes at least two. If D is odd, the half-turn edges on even m have cyclic distance m/2. On odd m the merged half-turn edges all have cyclic distance (m−1)/2. These lengths are strictly larger than the step lengths just used, so all boundary pairs are distinct. This attains the same minimum among nonrepeating requests in the stated range.

For example, five remaining cut states need three clean reads but eight one-batch reads to survive one wrong answer, and nine are not required: three adjacent-step/half-turn constructions are not added separately. More directly, D=3 uses one five-edge step family and three merged half-turn edges. The lower bound charges the two possible changes of a legal cell; it would be false for unrestricted subset queries.
