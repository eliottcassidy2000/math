# All optimal PSD binary-plane panels: seven linear orbits, four dual classes
Cycle 195/223, manifest 000180 (mapping class conjugacy / graph isomorphism; title only). Independent finite geometry.

Extend the preceding sharp maximum 11 result. Exact Schur enumeration of all 11-panels containing plane 0 (same code as pass194 replacing target 12 by 11, accumulating instead of returning) visits 155,529 states, 5,237,840 exact divisions, and returns 3344 panels. Every unrestricted panel has 11 planes and GL₄(F₂) is transitive on the 35 planes, so total count = 3344·35/11 = 10,640.

Take the lexicographic plane index order from pass194. Apply each elementary transvection x↦x+e_i x_j (i≠j) to each triple; these twelve generators generate GL₄(F₂) by row addition, including coordinate swaps as three additions. BFS on the 35-bit panel masks started from fixed-plane representatives produces these seven pairwise disjoint orbits.

| rep (indices) | orbit | Gram rank | stab order | dual orbit |
| --- | ---: | ---: | ---: | ---: |
| 0,1,2,3,4,5,6,7,15,24,33 | 840 | 8 | 24 | 3 |
| 0,1,2,3,4,7,15,24,25,32,33 | 2520 | 7 | 8 | 4 |
| 0,1,2,3,7,8,11,13,14,22,33 | 840 | 8 | 24 | 1 |
| 0,1,2,3,7,8,11,22,25,30,33 | 2520 | 7 | 8 | 2 |
| 0,1,2,3,7,11,12,21,22,29,30 | 1680 | 7 | 12 | 6 |
| 0,1,2,3,7,15,16,23,24,31,32 | 1680 | 7 | 12 | 5 |
| 0,1,3,6,7,9,12,14,16,18,34 | 560 | 7 | 36 | 7 |

All counts/ranks computed exactly with BigInt Schur elimination and BFS. Stabilizer sizes follow |GL₄(F₂)|=15·14·12·8=20160. Duality sends a plane to its orthogonal complement for dot product; it preserves intersection dimensions at ambient rank4 and normalizes GL via inverse transpose. The seven orbits merge into four dual classes: three pairs plus one self-dual. In particular the rank-8 pair is distinguished from the five rank-7 orbits. Point degree histogram separates all seven even before considering graph edges:
1: 1²2¹²7¹; 2:1⁴2⁶3⁴5¹; 3:1⁸3³4⁴; 4:1⁵2⁴3⁴4²; 5:1⁵2⁶4⁴; 6:1⁶2³3³4³; 7:1³2⁹4³.

Replay: use P,G from pass194; build a dictionary triple→index, and for each i!=j map each triple through bit transform v ^ (((v>>j)&1)<<i), sort, look up. For each of the 3344 solutions not in a previously explored orbit, BFS over these 12 permutations, including all discovered masks. Orbit sizes sum 10640; their intersections with plane0 have sizes 264,792,264,792,528,528,176 respectively, summing 3344. Compute dual by replacing each triple with the three nonzero v satisfying parity(v & u)=0 for every u in triple, and look up its BFS orbit. All code paths rely on a finite incidence enumeration, not a conjectured symmetry classification.

Archive: dual Burnside self-converse boundary 3181ab5f793a9dc21af31378a759f33e3ff5fed7; seven ternary-wreath register orbits 77c41ebbbe9916801e1ef5b8b6a5b7fcebb32cdb; tournament tiling hypercube fiber geometry c5e3b376d181c03254c8e7ffdae50cf7c009ad98. Peer connection: compare the metagraph's self-converse orbit contraction; here 7→4 is literal (one self-dual, three paired), with marked rank and distinct point histograms. This is an alternative exact symmetry dictionary, not evidence for a Fermat-prime cutoff.
