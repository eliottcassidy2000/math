# Sharp leading degree for any fixed number of wrong XOR reads

Fix t≥2. For r sufficiently large, the adaptive budget after a clean anchor for t wrong pair reads, with no rereads, is
```
ceil((t+1)r/2) + O_t(1).
```
This extends the [explicit two-error bank](https://github.com/eliottcassidy2000/math/blob/3c371fccb092240b5559036420aa762950537c00/research/dark-circle-adaptive-two-error-constant-overhead.md); the bound here is existential in the initial bank.

A truthful transcript must be (t+1)-edge-connected: otherwise the word obtained by flipping one shore of a cut of size at most t follows exactly that transcript by using at most t errors. The next query is unchanged at each step, so this also applies to adaptive protocols. Hence the minimum degree on that transcript is t+1.

For the upper bound put d=t+1 and first assume rd is even. Use a simple d-regular graph of girth at least 2t+1 and cyclic edge connectivity at least 2t+1. Such graphs exist at every sufficiently large permitted order by [Wormald's conditional cyclic connectivity theorem](https://www.sciencedirect.com/science/article/pii/S0095895681800214) and the [positive limiting probability of any fixed girth lower bound](https://www.sciencedirect.com/science/article/pii/S0095895681800226). Any cut of size at most 2t has a forest shore. A forest with s vertices and c components has (d−2)s+2c=(t−1)s+2c cut edges. Thus every such cut isolates one vertex or an adjacent pair: s≥3 already costs at least 3t−1>2t, and disconnected pairs cost 2d>2t.

After the first dr/2 reads, pick any candidate word x whose answers differ from the transcript at no more than t edges E. Every other candidate differs from x by a singleton flip or an adjacent pair flip (modulo global negation), because their difference has a cut of size at most 2t. Each such cut intersects E: otherwise its changed reads only add to the discrepancy of x, and the cut costs at least d>t. Therefore every label potentially flipped lies in the closed neighborhood S of the endpoints of E. This is the finite register retained after the first bank; its cardinality is at most 2t(d+1).

For each label in S, compare it to 2t+1 distinct labels outside S using fresh pairs. Outside S all candidate words agree with x in the consistent choice of global sign. Every extra reply, normalized by x's predicted XOR, directly tests the flip bit of that label. Majority is exact even if all t errors were reserved for that label. For large r the fresh comparisons exist because each label had only d initial reads and each new pair goes from S to its complement, so different labels in S never reuse an edge. The overhead is at most 2t(t+2)(2t+1). When rd is odd, decode on r−1 and finish with 2t+1 reads for the last bit. This adds only a constant. The argument does not apply at t=1: d=2 makes the forest-boundary cost independent of interval length.
