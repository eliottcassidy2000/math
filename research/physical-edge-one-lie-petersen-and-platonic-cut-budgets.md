# Physical-edge cut detection: Petersen 15→12, and a dodecahedral obstruction

Label the vertices of a simple graph by bits, modulo simultaneous complement. Decide the zero cut versus any nonzero cut. A report is the XOR across a specified edge of the host, each physical edge can be queried at most once, and at most one report is wrong. This is a physical-edge model, not the independent locator model or the [pooled endpoint model](https://github.com/eliottcassidy2000/math/blob/e3bbe5fd68cbc4358a0168e5b32f2c439de933e3/research/cross-band-endpoint-adaptive-theta-completion-all-mixed-sizes.md).

## Exact numbers and a universal lower bound

A fixed bank works exactly when its spanning subgraph has edge connectivity at least three: a word of cut weight two and zero have overlapping one-error balls. Cubic hosts that are 3-edge-connected therefore need every edge. A cycle, including the degree-two Moore graphs C3 and C5, is impossible even adaptively since the full data can be made identical. Petersen has girth five but 3-edge-connectivity, and its exact budgets are **15 fixed and 12 adaptive**. The tetrahedron K4 costs **6 and 6**. K5 (the complete comparison graph, **not** a Platonic skeleton) costs **8 and 7**: minimum degree three bounds the fixed cost below, and deleting two disjoint edges reaches eight.

Every solvable n-vertex simple host needs at least **n+2 adaptive reports**. On all zeros the queried subgraph H must be spanning and bridgeless connected, since every nonzero cut must see at least two queried edges. Assume total budget at most n+1. A stop on the all-zero path after n reads means H is a Hamiltonian cycle. Then changing the last response to one leaves a two-edge cut through the last edge at Hamming distance one, so on the positive branch at least one extra edge is needed. In fact it needs two: the singleton cuts at each end of that last edge are both at distance one, and no single fresh edge hits both. If the all-zero path instead takes n+1 reads, its last edge e cannot belong to a two-edge cut of H (the same final-response ambiguity would persist with no remaining read). Then H−e is a spanning bridgeless graph with n edges, hence a Hamiltonian cycle. The positive branch at its last edge again needs two more, a contradiction.

For complete hosts n≥5, query a Hamiltonian cycle. If exactly one positive at edge ab, open there, obtaining the path a,…,b. All surviving nonzero cuts are prefixes of that path up to complement. Choose an internal w not adjacent to either endpoint on the cycle. The two fresh edges aw and wb hit every prefix, giving n+2. Two positive reports always certify nonzero.

## Explicit finite certificates

For Petersen use edge order (zero-based):
`[[0,1],[0,5],[5,7],[1,2],[1,6],[6,8],[2,3],[2,7],[7,9],[3,4],[3,8],[8,5],[4,0],[4,9],[9,6]]`.
For K4 use `[[0,1],[0,2],[1,2],[0,3],[1,3],[2,3]]`. Each pair (e,S) below says: read e on the all-zero path; on its first positive read precisely the fresh edges in bit mask S until a second positive, then stop. With zero or one positive after finishing the relevant path return zero.

- Petersen: `[[0,6142],[1,7164],[2,14840],[3,2032],[4,18272],[5,20288],[6,6016],[9,29696],[8,24704],[13,20480],[10,2048]]`.
- K4: `[[0,30],[1,44],[2,48],[3,48],[4,32]]`.

Independent replay below checks all 6,712 transcripts (all root-normalized vertex words and zero or one lie at every depth). It certifies the upper bounds; the lower bounds above are not search-dependent.

```python
P = [[0,1],[0,5],[5,7],[1,2],[1,6],[6,8],[2,3],[2,7],[7,9],[3,4],[3,8],[8,5],[4,0],[4,9],[9,6]]
K = [[0,1],[0,2],[1,2],[0,3],[1,3],[2,3]]
for E, plan, q in [
    (P, [[0,6142],[1,7164],[2,14840],[3,2032],[4,18272],[5,20288],[6,6016],[9,29696],[8,24704],[13,20480],[10,2048]], 12),
    (K, [[0,30],[1,44],[2,48],[3,48],[4,32]], 6)]:
    n = 1 + max(max(e) for e in E)
    for x in range(1 << (n-1)):
        truth = [((x >> a) ^ (x >> b)) & 1 for a,b in E]
        if x: assert sum(truth) >= 3
        for bad in range(-1, q):
            asked = []
            def read(i):
                assert i not in asked
                b = truth[i] ^ (len(asked) == bad)
                asked.append(i)
                return b
            found = False
            for e,S in plan:
                if read(e):
                    found = any(read(j) for j in range(len(E)) if S >> j & 1)
                    break
            assert found == bool(x) and len(asked) <= q
```

## Literal dodecahedron: a pentagonal limit for the cycle-first strategy

The dodecahedral graph has 20 vertices and 30 physical edges. If the first bank is an entire Hamiltonian cycle and outside edges are held back until this bank ends, the sharp worst-case budget is **24**, not 22. After a lone positive e, every candidate with exactly two hits on the cycle already spent its lie. Opening the cycle at e makes these candidates the 19 proper nonempty path prefixes. A fresh chord between positions a and b distinguishes precisely the prefix cuts indexed by [a,b). The least cleanup is the greedy interval cover of [0,19): at the first uncovered index take an interval reaching farthest to the right. Feedback within this cleanup cannot lower that cost because the only ambiguous cleanup transcript is all zeros.

Use the generalized Petersen presentation G(10,2), with edges i--(i+1 mod 10), i--(i+10), and (i+10)--(10+(i+2 mod 10)). Enumerate undirected Hamiltonian cycles by rooted simple DFS, retaining only the orientation with second vertex less than last. For each cycle rotate every seam through the initial position and apply the interval cover rule. Replay gives 30 cycles, all with worst seam 4. A cycle realizing the bound is `[0,1,2,3,4,5,6,7,17,15,13,11,19,9,8,18,16,14,12,10]`; the cleanup lengths in its displayed seam order are `[3,3,2,4,2,4,2,3,3,2,3,3,2,4,2,4,2,3,3,2]`.

```python
n = 20
E = [(i,(i+1)%10) for i in range(10)] + [(i,10+i) for i in range(10)] + [(10+i,10+(i+2)%10) for i in range(10)]
adj = [set() for _ in range(n)]
for a,b in E: adj[a].add(b); adj[b].add(a)
def cycles(A, remaining):
    if not remaining:
        if 0 in adj[A[-1]] and A[1]<A[-1]: yield A
        return
    for x in adj[A[-1]] & remaining: yield from cycles(A+[x],remaining-{x})
def price(A):
    pos = {a:i for i,a in enumerate(A)}
    I = [sorted((pos[a],pos[b])) for a,b in E]
    I = [(a,b) for a,b in I if 1<b-a<n-1]
    s=k=0
    while s<n-1:
        s=max(b for a,b in I if a<=s<b)
        k+=1
    return k
out=[max(price(A[i:]+A[:i]) for i in range(n)) for A in cycles([0],set(range(1,n)))]
assert out==[4]*30
```

The minimum number of physical fixed queries for this cubic graph is 30. The unrestricted adaptive gap **22–24** remains; reordering the unread edges immediately after the first positive might improve on the cycle-first strategy. The geometric distinction is that a degree-two cycle has no way to cross its opened seam, whereas a cubic host supplies named third edges. Having pentagonal faces alone does not determine which seam queries suffice. This gives neither a degree-57 Moore existence result nor a Collatz descent rule.
