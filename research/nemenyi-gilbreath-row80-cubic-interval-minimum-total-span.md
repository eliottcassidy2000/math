# The shortest total-span one-wrong-report bank on the 24 named row-80 cuts

Keep the 24 verified marks and 24 bad witnesses from the [fixed-noise theorem](https://github.com/eliottcassidy2000/math/blob/5c47c13a22cf82a701571f85d8fa522eb544c34a/research/euclid-gilbreath-row80-sharp-fixed-interval-noise-law.md), but price a report by its physical rank span. Among **three-edge-connected banks of 36 fixed distinct intervals** on those 24 endpoints, the exact minimum total span is **738,233**. This complements the [length-optimal initial cycle for one wrong report with feedback](https://github.com/eliottcassidy2000/math/blob/0c2dc16bafd642ba912a45cfe0bad9bb6f8fc64a/research/gauss-gilbreath-row80-one-wrong-sharp-25-distinct-intervals.md). The optimal total span here is for a fixed cubic measurement graph; it is not a statement about all possible endpoint sets, nor a simultaneous minimum on its longest interval.

## Parity sets every gap's price

List the marked ranks in increasing order x1,…,x24. Each bad witness shifts exactly its corresponding selected mark, and no other selected mark, so any one-error certificate needs degree at least 3 at every mark. At 36 reports the graph is therefore cubic. Cubicity makes the boundary of the first k vertices have parity k mod 2. In a three-edge-connected bank every odd rank cut therefore has ≥3 crossing edges and every even one has ≥4. This is a restriction on the graph class: the single-mark witnesses do not imply that every successful arithmetic observer is three-edge-connected. Each interval contributes its length exactly once per consecutive rank gap it crosses, giving the bound

    Σ_{k=1}^{23} (3 + 1[k even]) (x_(k+1) − x_k) = 738233.

## Attaining graph

Use the Hamilton cycle that goes up the odd-index rail, crosses from vertex 23 to 24, comes back down the even-index rail, then closes from 2 to 1. Add the matching with edge (1,24) and edges (2,3),(4,5),…,(22,23). The graph is simple and cubic.

The Hamilton cycle crosses each rank gap exactly twice. The matching crosses each odd gap once and each even gap twice, attaining the weighted bound at every gap. To prove it is three-edge connected, a cut with more than two cycle edges is already safe. Otherwise each side is an arc of the cycle. If 1 and 24 are separated, their matching edge crosses. If they are on the same side, the other arc cannot cross either rail junction (one junction uses 1 and the other uses 24); it lies entirely on one parity rail. Every matching edge joins opposite rails, so that arc has a crossing matching edge. This proves the required connectivity and hence the full finite one-wrong-report certificate.

The rank formula generalizes to any even number ≥4 of ordered marks for degree-three connectivity, with the same construction. It does not turn the finite arithmetic certificate into an infinite Gilbreath theorem.
