# Gilbreath first-hit certificates with only pair XORs: sharp noisy cycles versus fixed graphs

2026-12-22. Connects [Hadamard's literal moment and raw-bit budget](https://github.com/eliottcassidy2000/math/blob/e801f7e53496ec6f9f567216742988952df02afb/research/hadamard-gilbreath-binary-moment-fiber-rank-cooling-budget.md), the [unrestricted adaptive XOR bound](https://github.com/eliottcassidy2000/math/blob/80d31b600190e0a943994e29e77d72100b775dd9/research/erdos-gilbreath-adaptive-one-lie-cooling-and-first-hit-sharp-no-repeat-thresholds.md), and graph support in [Shannon's signed chart erasure law](https://github.com/eliottcassidy2000/absolute-shtuka/blob/54117b10211fd3534873be163ba47cea7fa12287/research/shannon-project03-signed-tournament-graph-chart-erasure-distance.md). Only the already binary free spill cone is being certified. No arithmetic assumption about actual future prime gaps is introduced.

## Exact threshold

A known target binary word x of length n has exactly W-1 ones in its first n-1 slots and x_n=1. We want to certify that the first hit of cumulative weight W occurs at n. A protocol must accept the target under any one wrong report and reject every word for which that first hit is false under any one wrong report. It may reject other valid words. Only singleton and two-slot XORs are legal. Represent a singleton by an edge to a permanent zero root 0; the n+1 vertices are all physical bits and the root. Set N=n+1. For n>=3:

| protocol | exact worst-case reports |
|---|---:|
| adaptive, repeated pair allowed | N+1=n+2 |
| adaptive, distinct pairs only | N+2=n+3 |
| fixed, distinct pairs | ceil(3N/2) |

Unlike arbitrary full-word XORs, these bounds do NOT depend on W. The hard noise threshold comes from each named physical bit, not from the dimension of the largest affine subspace inside the valid family. With n=1 or2, repeated adaptive threshold remains n+2, while the distinct-pair model cannot tolerate one wrong report with only those vertices (not enough incident edges).

## Lower bounds

Flipping any one bit of x produces an invalid word: if it is before n, the cumulative weight immediately before n changes by one, and if the last bit flips, no hit occurs at n. Flipping everything except the permanent root also gives an invalid word because the last bit changes. Thus for *each vertex*, including the permanent root, there is an invalid competitor whose true answer differences are exactly the incident edges. For the root use the complement of all n bits. This observation persists even when a competitor has an entirely different first-hit time.

For fixed queries, the radius-one Hamming neighborhoods of target and each invalid competitor must be disjoint. Therefore every vertex degree is at least three. Counting edge endpoints gives ceil(3N/2). The same lower bound holds with repeated edges.

For adaptive queries, follow the truthful target transcript. Its query graph must have every degree at least two: an incident degree of zero or one lets that invalid competitor imitate the entire truthful transcript with at most one lie. Thus at least N queries are necessary. If total worst case were N, the truthful graph would be 2-regular. Consider the final queried edge e, and an invalid competitor associated to one endpoint. It differs on just e and one earlier query. The transcript in which the target lies only at e is therefore also consistent with this invalid competitor lying on its one earlier discrepancy. Both give identical adaptive choices, and no extra query remains. Thus N+1 is necessary.

For adaptive DISTINCT pairs, suppose worst case <=N+1. There are two possibilities.

1. Truthful path length N. It has all degrees exactly two. At the last query e, consider the target lying on that answer only. Either endpoint of e gives an invalid vertex-flip competitor sharing this transcript, with its own lie on the other incident edge. To distinguish BOTH competitors from the target with just one remaining truthful read, that read must touch BOTH endpoints of e. The sole such query is e, already used. Hence impossible.
2. Truthful path length N+1. The last edge must have both endpoints of degree at least three, else the last-answer ambiguity from the preceding paragraph's unrestricted lower bound defeats the protocol outright. Since total degree is 2N+2 and all degrees at least two, those two endpoints have degree exactly three and all others exactly two. Remove the last query: the first N edges form a 2-regular graph. Now consider the target lying on the Nth query e. The same two endpoint competitors share that transcript, and only one additional query is available. It would have to repeat e. This is forbidden.

For clarity, after the Nth/last truthful-prefix event the invalid competitors have already spent their single lie, as has the target; the additional observed answer must distinguish all of them. This proof includes edges incident to the root by the complement competitor. It does not assume that the verifier reconstructs the word.

## Optimal constructions

Read a cycle through all N vertices (for N=2 use the two parallel copies). Every alternative assignment with the root fixed differs on an even nonzero number of edges, at least two. Compare reported responses to the known target. Zero discrepancies certifies x, more than one rejects. For exactly one discrepancy e, the target could have lied at e, or an alternative assignment could have exactly two actual differing edges and lied at the other one. In the latter case e is necessarily a real difference and its one lie is spent. Requery e. Accept iff the repeat matches the target. This uses at most N+1 reads, and in fact distinguishes x from every other assignment, not only invalid ones.

For distinct pairs and N>=5, choose a vertex z adjacent to neither endpoint of e in the cycle (and different from both). Query the two fresh edges of the length-two path through z from one endpoint to the other. Their XOR is precisely the original response on e. With the lie already spent, they cannot BOTH agree with the target if e really differed. Accept iff both agree. This uses N+2 distinct edge reads. For N=4 use fixed K4 with six edges, also N+2. For N<4 no simple graph has minimum degree three.

For the fixed construction choose a 3-edge-connected simple graph with exactly ceil(3N/2) edges. For even N>=4, take the cycle plus its opposite-vertex perfect matching (N=4 gives K4). Every proper nonempty cut crosses at least two cycle edges; if it crosses exactly two, one shore is a consecutive cyclic interval and some opposite matching edge crosses. For odd N>=5, start with the preceding even graph and subdivide two distinct edges with the SAME new vertex. This adds one vertex and two edges. It remains simple by choosing disjoint edges. Any cut splitting old vertices has at least as many crossing edges as the old cut (each subdivided path crosses if its original endpoints are split); isolating the new vertex crosses four edges. Hence its minimum cut is at least three. The rooted cut code of any such graph has distance >=3, so radius-one reports identify the assignment uniquely. This attains the lower bound. The method uses comparisons between actual named slots; it does not replace them by arbitrary parities of long subsets.

On a length-216 first-hit certificate (e.g. the genuine record studied in the linked work), the pair-only costs are therefore 218 adaptive repeated, 219 adaptive distinct, and 326 fixed distinct, against the much smaller arbitrary-XOR witness budgets. These numbers are conditional on using the free binary word model and on counting the first-hit slot within that length. They are not a lower bound on using prime-specific extra information.

## Exact replay

The following independent integer loop checks every target with the last bit 1, every input and every possible location of at most one lie for n=4..8. It validates the distinct-cycle upper construction on all 509440 branches; the general lower bounds above are proofs.

```python
count=0
for n in range(4,9):
    N=n+1
    cycle=[(i,(i+1)%N) for i in range(N)]
    def val(x,e):
        a,b=e
        return ((x>>a)^(x>>b))&1
    for x in range(1<<(n-1),1<<n):
        for y in range(1<<n):
            for lie in range(-1,N+2):
                pos=[0]
                def read(e):
                    j=pos[0]; pos[0]+=1
                    return val(y,e)^(j==lie)
                bad=[i for i,e in enumerate(cycle) if read(e)!=val(x,e)]
                accept=not bad
                if len(bad)==1:
                    a,b=cycle[bad[0]]
                    z=next(k for k in range(N) if k not in (a,b)
                           and all(set(e) not in ({a,k},{b,k}) for e in cycle))
                    accept=read((a,z))==val(x,(a,z)) and read((z,b))==val(x,(z,b))
                assert accept==(x==y)
                count+=1
assert count==509440
```

## Three fresh archival mechanisms

* [July PSL(2,7) square-cochain certificate](https://github.com/eliottcassidy2000/math/commit/792c76dc788babf48a2a36fbb31bac2176bd23b9): edge responses are literal coboundaries; cycle sums detect inconsistency. Our cycle uses that identity to locate whether one lie has been spent, then a fresh two-edge path replaces a forbidden reread.
* [March self-converse metagraph backbone](https://github.com/eliottcassidy2000/math/commit/76613231b66a6c262d7e6687ee683c6ac67b3c4d): the self-converse backbone's parity and connectivity are distinct registers. Here a connected cycle is sufficient adaptively, whereas a fixed bank must retain three-edge connectivity, not just ordinary connectedness.
* [March tournament as coding theory](https://github.com/eliottcassidy2000/math/commit/2c5bea9c5a0aa2abbcf2361f2037b55e7604b109): arc flips are Hamming errors, but taking an unmarked quotient may hide them. Here every physical endpoint, even the zero root, has a distinct invalid flip witness. This is why the degree counting lower bound cannot be passed to an unmarked quotient.

Next arithmetic target: identify a restriction of admissible prime-gap completions that disables some of these isolated-flip or total-complement competitors, or finds a bounded query hypergraph valid for all true prime tails. Merely using a different abstract graph or a parity code cannot establish the infinite Gilbreath boundary.
