# Two odd hubs fit in a full modular chart: use both fixed ends

This is the cyclic counterpart to [the consecutive chart with one odd hub](./hadamard_erdos19_one_odd_hub_fixed_endpoint_20261212.md). Take a connected bipartite intersection graph of the large edges of a linear hypergraph, occupying the entire ambient order N. Suppose exactly two hubs have odd size, each with a private vertex. Write J for the number of shared vertices (each belongs to one hub of each side). Remove one private token from each odd hub for now.

* If J is odd and the two odd hubs are on **opposite** sides, there is a two-color sum chart.
* If J is even and the two odd hubs are on the **same** side, there is a two-color sum chart provided at least two further private vertices remain on that side.

These claims include arbitrary compatible ordinary pairs, but are about that component in its own modulus, not translation into arbitrary larger charts.

After reserving the two tokens, every hub is even. The parity of each side's remaining private count is J modulo two: the total incident size on that side is even, and each shared vertex contributes one. Use the even-hub matching switches to remove cycles. In the opposite-side case, each side has at least one remaining private vertex by odd parity. Switch and splice the paths as in the one-odd proof; the result has unlike endpoint colors (RB), forced by parity, since each splice consumes two ends of one color. In the same-side case, the private count of that side is positive and even; the other count is even as well. The endpoint steering in the one-odd proof gives an end of the preferred color, and parity forces the other end to have that color too.

Attach the two reserved tokens at matching-colored endpoints using the color each token does not require. These connectors need not be blocked since neither endpoint demands their color. Each added terminal will use the fixed point of its required reflection. The rest of the arc pairs needed for the chart are entirely inside actual hubs.

**Why the modular address fits exactly.** N has the parity of J, since the original total number of private vertices is even. Name the color required by the first token red, use red sum 0 and blue sum 1 in Z/N, and start the alternating path with the blue edge at label 0. Label along it by 0,1,−1,2,−2,… . These N consecutive entries of the zigzag are distinct modulo N. If N is odd, the last label is −(N−1)/2, which is fixed by blue (twice that label is 1 modulo N); this is the opposite-side case. If N is even, the last label is N/2, fixed by red; this is the same-side case. The two required endpoint colors therefore match exactly. At each interior vertex both reflections are the incident zigzag edges, and all required nonfixed mates came from the actual hyperedges. The unused colors at connector endpoints cause no ordinary-pair conflict.

The difference from consecutive integer addressing is literal. In the cyclic chart a reflection can fix both 0 and N/2, or two different reflections can each contribute a fixed point. The mixed-coordinate parity decides which of these two topologies is available.
