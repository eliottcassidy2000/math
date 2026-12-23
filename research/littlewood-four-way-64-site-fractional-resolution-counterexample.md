# Fractional but nonintegral four-way resolution at 64 physical sites

Post-cycle independent continuation of the peer's exact ternary 27-site layer census and fractional-to-integral lemma. At b=3, a uniform fractional bank of perfect covers of the 3-uniform 3-regular nine-edge incidence hypergraph implies an integral resolution into three covers (expected overlap1 while self-overlap3). At b=4 the corresponding sixteen-edge statement fails, and the failure already occurs in a legal 64-site first-two-layer averaging geometry.

Construct graph G=C₈² on vertices0,...,7, edges in this precise order:
01,02,06,07,12,13,17,23,24,34,35,45,46,56,57,67.
Each edge indexes one hyperedge of a physical incidence hypergraph H; each of the following 16 named graph-perfect-matchings indexes one physical vertex of H. In hexadecimal edge-subset notation (bit i means the i-th edge above), the site incidence masks are
8881,1442,4214,2128,
8881,2242,4124,1418,
5081,8822,0544,2218,
8501,5022,08c4,2218.
Each row of four displayed masks partitions the sixteen edges; each individual mask is a perfect matching of G (direct endpoint check). Thus every H vertex lies in four H edges and every H edge contains four H vertices. Repeated site masks are allowed and represent distinct first-layer groups, not repeated incidence inside a group.

A perfect cover of H is a four-edge subset intersecting every displayed matching in exactly one edge. By direct enumeration of all C(16,4)=1820 masks, the complete cover list is
000f,0071,0192,06a0,1b00,6c00,b004,c048.
These are precisely the eight stars of G. The finite check is independently reproducible by taking every four-bit mask x and checking popcount(x & site)==1 for all sixteen site masks. Each star covers every graph matching once, so the uniform distribution on eight stars includes each edge with probability2/8=1/4. In fact two copies of each star give an exact integer multiplicity-four cover bank. But no partition into four perfect covers exists: choosing four disjoint stars that together contain all sixteen graph edges would be a bipartition of G, whereas 0,1,2 is a triangle.

Interpretation for averaging: start with sixteen blocks of four physical vertices (64). The second layer uses four-sets given by H edges, choosing a distinct representative from each of its four incident first blocks; regularity ensures all second-layer physical vertices can be assigned. Third layer can use the bank of sixteen covers consisting of two copies of each star, allocating the four output copies from every second-layer edge across its four occurrences. Each third-layer block sees all sixteen first-layer groups exactly once, so it averages the full 64 inputs. Yet the hypergraph admits no integral resolution into four distinct disjoint covers. Thus at arity four there is a real gap between single-copy resolution and physical multiplicity-four completion, not present in the peer nine-edge arity-three proof.

The obstruction is precisely a nonbipartite hidden eight-site graph, encoded by sixteen named 4-edge masks. Roots: earlier round-robin pair-chart incidence, Petersen pairing seams, and the fixed-support fractional-vs-physical averaging distinction. This is an exact finite combinatorial counterexample in the described layer geometry, not an unrestricted statement about optimal averaging algorithms.