# Exact distinct pair-bank size for any fixed number of wrong reads

Extend [Littlewood's one-wrong-read bank](./littlewood-gilbreath-one-wrong-read-pair-bank.md). A report on the named pair ij is x_i XOR x_j XOR c, where c is the unknown common offset. The goal is to recover the relative optional bits (up to a global flip), despite at most r arbitrary erroneous reports. For every integer r≥2, put d=2r+1. For even t≥3d, and odd t≥3d+1, the exact number of distinct pair reports is **ceil(dt/2)**.

To see the graph conditions, the differences between two report words are either the cut of a difference mask, or its complement according to the offset difference. Conventionally use only nontrivial cuts for the first case. Thus it suffices that every nontrivial cut has at least d edges and every cut leaves at least d uncut edges. The degree lower bound already forces ceil(dt/2), because changing one optional bit with the offset fixed changes exactly its incident reports. Complementing all retained point sets gives the same protocol when the available width is t−2: the XOR over all optional bits is absorbed into the common offset.

## Even order t

Use the cycle on Z/t, put in every distance 1 through r, and add the antipodal matching. This is a simple d-regular graph. It contains floor(t/3) vertex-disjoint consecutive triples, each a triangle since r≥2; hence any cut leaves at least floor(t/3)≥d uncut edges.

Here is an elementary cut check. Regard a nontrivial cut as a cyclic binary word, and let C_j count the mismatches with its shift by j. The distance-j edges contribute C_j for 1≤j≤r. Every nonzero C_j is even. If none vanishes, they contribute at least 2r. If the antipodal matching has a crossing, that is enough; if it does not, the word repeats after t/2 and each nonzero C_j is at least four. If some C_j vanishes, the least cyclic period g satisfies 2≤g≤r. Only multiples of g can have C_j=0, and all others contribute at least 2t/g because the word is t/g copies of a period. The total is at least (r−floor(r/g))*2t/g≥t, so again at least d.

## Odd order t

Start with the even construction on t−1 vertices. Take r+1 edges of its antipodal matching, delete them and replace each by a path of length two through a single new vertex. Every old degree is d and the new degree is d+1. For any cut which is nontrivial on the old vertices, each replaced edge that crossed still contributes one crossing after the swap, and no old crossing is lost. A cut whose old vertices all lie together has d+1 crossings if it separates the new vertex. The consecutive triangles are untouched, since antipodal edges belong to none of them. Thus the same two distance properties hold, with the edge count ceil(dt/2).

This is a sharp robustness result for the parity-report model, not a test for the integer overflow invisible to parity.
