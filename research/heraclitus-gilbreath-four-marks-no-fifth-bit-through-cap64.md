# A fifth marked source, not just a wider cap, changes the next-driver read

Extend the [four-mark small-cap observer](https://github.com/eliottcassidy2000/math/blob/453460edb64a39f5e0f538feb6305c84df03f0c0/research/nemenyi-gilbreath-four-boundary-first-four-bit-cap22.md) past the next binary digit threshold. With four known strict marks and an arbitrarily long exact outer-driver history, **no cap through 64 can force five adaptive next-value digits**. At cap 38 the exact four-mark worst case is four, whereas [Riemann's five-mark witness](https://github.com/eliottcassidy2000/math/blob/f79c70cfe8695a2ba6e3881b16bd825120f856de/research/riemann-gilbreath-five-marks-first-five-bit-cap38.md) forces five at that same cap. Thus adding the fifth mark is essential to that first obstruction. This is a finite all-history observer result, not a result on prime inputs.

## A direct separating fixture

At cap 38 take marks (31,6,37,30). The subsequent common full-interval apices are (17,11,6,4). Read 0 as a raw 0 and 1 as a raw 38. The exact next fiber is:

```
00010 -> 1
00110 -> 3
00001 -> 5
00000 -> 9
00111 -> 17
```

Direct difference triangles for all 32 five-bit extensions give exactly this set. Answering as 1 forces the four higher digits individually. The closure below supplies the converse.

There can be eight next values without a fifth required digit. At cap 44, four marks (1,30,19,15) and history (7,7,4,3,1) give exactly (1,5,7,9,13,19,21,23) and need four reads, not three. Direct absolute differences on all 64 raw continuations independently reproduce this fiber.

## Closure audit

The state is the four innermost values on the current right edge, ordered outer to inner as (a,b,c,d). A new extreme either keeps or reflects the innermost value: z=d or C−d. Both choices are possible for each actual history: the new all-extreme adjacent parent is Pascal parity of the extreme tail, whose new endpoint bit has coefficient one. Set y=|c−z|, x=|b−y|, and update to (|a−x|,x,y,z). Group both successors of every state by the observed outer value. A reachable set thus consists of exactly the possibilities after its observed history, and sets can merge without losing futures. Initialize from the right edge of each length-four strict word. An empty-queue closure covers every finite history, not only the longest one visited.

All future outer values have one common parity since raw additions are all even and absolute subtraction is XOR modulo two. Remove this known bit. Any output fiber with at most five values takes at most four digits by choosing any informative digit and recursively repeating. For larger fibers test every useful bit as first query; a tree of depth d exists iff some such bit leaves two subfibers whose trees have depth at most d−1. At even caps ≤32 the known parity leaves at most four digits to begin with. At odd caps each new raw parity determines the raw extreme via Pascal inversion, so one observed low digit suffices, as in the earlier observer result.

```
cap roots reachable_sets max_next_fiber
34  292705  334452  7
36  367764  416077  7
38  456449  514055  7
40  560246  626185  7
42  680820  757331  7
44  819845  907269  8
46  979199  1079384  7
48  1160645  1272478  7
50  1366256  1493801  7
52  1598013  1740409  8
54  1858087  2017392  7
56  2148629  2324995  8
58  2472054  2668925  7
60  2830588  3045892  7
62  3226837  3465961  7
64  3663258  3923999  8
```

Independent checks at caps 18 and 20 reproduced 29,608 and 43,872 reachable sets from the original Small-cap audit. The following complete pseudocode reproduces the test; packing each ordered state in base C+1 and storing singleton states separately speeds it up.

```text
for C in [34,36,...,64]:
    roots = {right_edge_of_difference_triangle(m)
             for m in cartesian_power(1..C-1, 4)}
    enqueue each root as a singleton; deduplicate all sets canonically
    while queue not empty:
        S = dequeue()
        G = dict of output -> set of states
        for (a,b,c,d) in S:
            for z in [d,C-d]:
                y=abs(c-z); x=abs(b-y); o=abs(a-x)
                G[o].add((o,x,y,z))
        assert all keys of G have the same low bit
        if len(G)>5:
            assert fits_four_digit_reads({o//2 for o in G})
        enqueue the new nonempty groups in G
```

The cutoff for four marks above cap 64 is not settled. The two observer fixtures and the independent five-mark witness separate arithmetic knowledge of the full next integer from mere counting of its possible values.
