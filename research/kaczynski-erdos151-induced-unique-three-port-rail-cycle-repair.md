# Erdős #151: the unique three-port rail cycle is reducible at every length when induced

This is a physical extension of the [86-bank and actual-choice result](https://github.com/eliottcassidy2000/math/commit/0ede01e89aefd7cc68359235b29ebc2cd29b077e), and responds to [Euler's obstruction to forcing exit from the three-port regime](https://github.com/eliottcassidy2000/math/commit/cc2dd94febf0f8738b942790b915385b8a024352).

Retain the full 132 uniquely eligible charts in the last scanner (append the record {A,c,p,f,B,port} whenever ports.length===1). All have eight residual vertices, and only the following marked graphs occur. A is the list of adjacency bit rows, P the incoming mark set, w the only eligible outgoing site, Q its residual neighbor set.

| A | P | w | Q | count |
|---|---|---:|---|---:|
|192,132,66,48,200,200,53,51|0,2,3|1|2,7|18|
|192,132,66,48,200,200,53,51|0,1,3|2|1,6|18|
|192,144,224,224,98,28,29,15|0,1,5|4|1,5,6|96|

The first two rows have two-port outputs, so they cannot occur in a circular chain of uniquely eligible charts (two-port states have multiple options). Only the third row can occur.

## The geometric repair

Let S be an **induced cycle** consisting of centers of that third marked chart, with the actual predecessors and unique successors the two cycle neighbors. Suppose G-S has been legally triangle-NAE colored. At each center name the local residual chart coordinates as in the third row, so 4 denotes the successor, predecessor was already removed, and the seven other coordinates are exterior vertices. The exterior link after deleting both rails is bipartite, shores A={0,1,2,3} and B={5,6,7}. Its edges are exactly

    06,07,17,25,26,27,35,36,37.

The outgoing common set Q={1,5,6}. **It can always be made monochromatic in the spoke readout without making an exterior triangle monochromatic.** Let b be the complement of the frozen color of edge 1--7. Assign spoke color b on vertices 1,5,6,7 and 1-b on vertices 0,2,3. In the bipartite exterior link all edges have differently colored spokes except 1--7, which is safe by the definition of b.

These choices are made independently at every center, even if exterior marks overlap as physical vertices. Each rail edge joins two centers and its common exterior neighbors see a constant spoke word at the outgoing center. Give the rail edge the opposite color from that constant. Every triangle containing the rail edge is then safe regardless of the incoming center's three spoke colors. Since S is induced and the physical graph is K4-free, there are no all-center triangles (a cycle of length at least four) or other center-center edges to check. This gives a legal full extension, contradicting minimality.

Thus a first return consisting solely of uniquely eligible states cannot be an induced cycle, of ANY length. The argument does not need a common proper-bipartite phase, which could have parity frustration. It uses just one controlled wrong-shore spoke exactly at site 1, with its surviving edge 1--7 setting the phase. It does not solve a chorded return or an open terminal that has multiple eligible directions.

Archive routes: the [unit-slope Young boundary] gives the two-step guard idea; the [single-port Ferrers path] records the site identity rather than count; the [K4 XOR cut rule] suggests testing the literal color on the only equal-spoke edge. The decisive construction here is the explicit nine-edge link and forced monochromatic output, not an appeal to an analogous theorem.
