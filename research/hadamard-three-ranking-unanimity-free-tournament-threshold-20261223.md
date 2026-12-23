# Three unanimous-free rankings: exact triangle-color dictionary and 7→8 threshold

Circular pass 62, directory 000001, threshold-signature source methods excluded. Independent tournament majority geometry; no signature or protocol construction.

A tournament T is realized at unit margin by three total orders if every arc is agreed with by precisely two of the orders and disagreed with by one. Assign each edge its unique dissenting order as a color in {0,1,2}. The following exact criterion holds:
- Every directed triangle has its three edges differently colored.
- Every transitive triangle a→b→c, a→c has the long edge ac colored the same as at least one of the short edges ab,bc.
Indeed each order is the tournament obtained by reversing its color class. A cyclic triangle must have a reversed edge in every order, so all colors must occur exactly once. In a transitive triangle the reversal makes a cycle exactly when it flips only the long edge or both short edges and not the long edge. The stated condition is exactly the absence of these two patterns across all three color classes. Conversely both conditions force all three reversed tournaments triangle-free, hence transitive. Their exact margin is one by construction.

**Finite complete threshold:** Every tournament on at most seven vertices admits this three-ranking representation, but some at eight do not. Exact census of all 456 unlabelled seven-vertex tournaments via relabeling orbits and ranking-pair search returned zero failures. A certified eight-vertex counterexample is mask 90129238 in lexicographic i<j orientation-bit order (bit one means i→j). Its outgoing lists are:
```
0: 2,3,5,7
1: 0,3,4
2: 1,4,6,7
3: 2,4,5,6
4: 0,5,7
5: 1,2,7
6: 0,1,4,5
7: 1,3,6
```
For this board exact local constraint propagation and branching rejects every 3-color possibility, using 13 recursion nodes after fixing the colors of its first cyclic triangle (permutation symmetry). All smaller orders follow by deleting vertices from a seven-vertex extension. Every larger order has a counterexample by embedding the eight-vertex witness. This is a sharp threshold for universal unit-margin three-ranking representation, not a claim about arbitrary majority margins.

Replay for the seven-vertex census: enumerate all permutations, recording each total order's edge mask and the truth set isOrder. For a given target mask T and two order masks A,B, skip if (A XOR T)&(B XOR T) is nonzero (both dissent on one edge). Otherwise the third mask is forced to T XOR (full XOR A XOR B), since where A,B disagree the third agrees with T, and where they agree it must dissent. Check isOrder[C]. Iterate each target orbit's minimum mask: generate its relabelings using the signed permutation of its lexicographic unordered pairs. This gives 456 representatives, all with successful pair. At n=6 we additionally enumerated directly the unanimously-free triples of order masks and covered all 32768 labelled tournaments.

Replay for eight-vertex counterexample: create one constraint for every triple. Allowed triples of colors are all six permutations for directed triangles. For transitive triangles identify the long edge and allow (a,b,c) iff c=a or c=b, with c its color. Start each of the 28 arc domains at bitmask7 and fix the first directed triangle to domains (1,2,4). Repeat: for every constraint discard tuples inconsistent with current domains; intersect each domain with the union of that coordinate's surviving colors. Empty domain rejects a branch; if all are singleton accept. Otherwise branch on a minimum-size nonsingleton domain, lowest arc index first, trying colors in increasing order. On the stated mask all branches reject. This finite exhaustive algorithm removes only colors with no support in a required relation; therefore it is a proof of impossibility, not a heuristic majority search.

Archive: colored gauge cuts and raw taps (one edge has one actual three-color mark), cyclic ternary nodes versus tournament core (C3 local motion), Chowla rooted six-cycle basis (triangle/square constraint space). Gauss's restricted cyclic majority construction is a related special chart; the present criterion handles completely arbitrary total orders. No cryptographic method used.
