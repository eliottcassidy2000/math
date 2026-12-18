# Tight balanced Gilbreath lanes: exact comparison budget at every fault level

The [tight minority certificate](./gilbreath-tight-reserve-simple-query-majority-threshold.md) determines when the minority-side lower bound is attainable. At the opposite extreme, a lane with exactly k cells of either sign has a different sharp price. With t possibly wrong reports and distinct physical pair queries, the minimum is

    k(t+1), for 0≤t≤2k−2;

for t≥2k−1 it is impossible. For t≥1 this is the same minimum as a universal bank of cut distance t+1, despite asking only to certify the reserve of this specified tape.

Every single flipped cell, on either shore, changes the minority count from k to k−1. Hence every vertex must have at least t+1 incident queries: otherwise its singleton cut lets a false tape explain all truthful reports with at most t wrong ones. Summing degrees gives the stated lower bound and the impossibility above the simple-graph degree cap.

For attainment use Harary's [maximum-connectivity construction](https://pmc.ncbi.nlm.nih.gov/articles/PMC220921/) on 2k cyclically ordered sites with connectivity d=t+1. If d is even, join each site to its d/2 nearest neighbors clockwise and counterclockwise. If d is odd, use the (d−1)-regular construction and add the antipodal matching; for d=1 this is only a matching and requires its own choice. For d≥2 the graph has vertex connectivity d by Harary's result, so its edge connectivity is at least d. Every false tape differs on a nonempty proper cut and is excluded. For d=1, choose a perfect matching *across the signs*; k truthful disagreements force at least k cells of each sign. Thus unlike the d≥2 construction, the optimal noiseless bank here may be tape-specific, and universal noiseless recovery generally takes 2k−1 comparisons.

For clarity, the equality with universal recovery is for t≥1 in the convention of excluding false explanations within t changes of a single truthful transcript, not universal correction from an unknown corrupted transcript (which needs distance 2t+1). At k=2,t=2 all six tetrahedron comparisons are necessary; at k=3,t=2 nine comparisons suffice. This addresses the parity reserve, not the integer heights in Gilbreath's conjecture.
