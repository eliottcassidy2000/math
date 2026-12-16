# Which phases can lose a collision symbol?

**PROVED by a finite-state certificate.** Use [the seven-site collision observation and its numbering](RULE30-NIM-SEVEN.md). A periodic schedule of symbol maps can use six labels at one phase and still recover periodicity of the first five traces from periodicity of the output. The shortest such schedule has **three phases**. It uses the following successive identifications.

| Phase | Identifications | Alphabet size |
|---|---|---:|
| 0 | $(3,5)$ and $(4,7)$ | 6 |
| 1 | none | 8 |
| 2 | $(5,7)$ | 7 |

This schedule has $336$ possible label triples before imposing any dynamics, compared with $343$ from the static seven-label code. The resulting output is nonperiodic on the actual single-seed orbit by the two-column decoder.

For a one- or two-phase schedule, **any phase with at most six labels** permits a controlled example with periodic output and at least six nonperiodic site traces. Even for an arbitrary finite period, **one phase with four labels or fewer** permits periodic output and all seven traces nonperiodic. These negative results concern the free-exterior strip, including an arbitrary nonlinear two-bit projection of the three observed bits at the designated phase.

## Proof

As in the static argument compare ordered pairs of seven-bit states. For a schedule, add a phase coordinate, which advances by one on each transition. Equal observed symbols are now required under the map at that phase. Take the union of the discrepancy masks on all states reachable from and able to reach a diagonal state, using only diagonal states at phase zero for the endpoints. Every finite path between such diagonal states closes through a common strip path: all diagonal states are mutually reachable on the underlying strip and the zero state has a loop for padding to the required phase. The static concatenation argument therefore applies. Conversely for an output of period $p$ and a schedule of period $d$, comparing repeats of the same seven-bit state at spacing a multiple of $dp$ gives the same periodic recovery on all undiscrepant sites.

The checker obtains mask 96 for the displayed schedule, leaving the first five sites undiscrepant. For period two, merge a single pair at phase zero and read the full symbol at phase one. The same 28 masks as in the static table occur, including mask 127 for the additional double merger $(3,5),(4,7)$. Thus the same partition argument rules out any six-label phase, since further identifications preserve witnesses. Rotating the schedule does not change that conclusion.

Finally any four-label map identifies two of the symbols $0,1,2,4,6$. For each such pair there is a witness differing at just **one output date** before coarsening. More precisely, for every site there is a paired loop, starting at equal states and returning to equal states, differing at this site at some time, whose only possible raw symbol disagreement is the designated pair at a single date. Different sites can use different loops. To check this, allow one exceptional step between a forward reachable state of the unmerged graph and a state coreachable to the diagonal. Use arbitrary diagonal paths and waits at the zero state to align this exceptional date with the desired phase. Concatenation covers all seven sites for any scheduled period.

## Replay

Run the following after the [static checker](RULE30-NIM-SEVEN.md#replay), retaining its Python definitions.

~~~python
A, B, C, E = [(3,5)], [(4,7)], [(5,7)], []
def scheduled(seq):
    labels = []
    for pairs in seq:
        row = list(range(8))
        for i,j in pairs:
            row[j] = i
        labels.append([row[symbol(z)] for z in V])
    def wave(edges, sign):
        seen = {(u,u,0) for u in V}
        stack = list(seen)
        while stack:
            a,b,k = stack.pop()
            k = (k+sign) % len(seq)
            f = labels[k]
            for u in edges[a]:
                for v in edges[b]:
                    if f[u] == f[v] and (u,v,k) not in seen:
                        seen.add((u,v,k))
                        stack.append((u,v,k))
        return seen
    mask = 0
    for a,b,k in wave(out,1) & wave(back,-1):
        mask |= a ^ b
    return mask

assert scheduled([A+B,E,C]) == 96
for pair in combinations(range(8),2):
    assert scheduled([[pair],E]) == ambiguity(pair)
assert scheduled([A+B,E]) == 127

f = [symbol(z) for z in V]
G = {(a,b): {(u,v) for u in out[a] for v in out[b] if f[u] == f[v]}
     for a in V for b in V if f[a] == f[b]}
R = {s: set() for s in G}
for s in G:
    for u in G[s]:
        R[u].add(s)
def step(states, edges):
    return {(u,v) for a,b in states for u in edges[a] for v in edges[b]}
left, right = reach(G,D), reach(R,D)
possible = step(left,out) & step(right,back)
for pair in combinations((0,1,2,4,6),2):
    mid = {(a,b) for a,b in possible if {f[a], f[b]} == set(pair)}
    before = reach(R, step(mid,back) & left) & left
    after = reach(G, step(mid,out) & right) & right
    mask = 0
    for a,b in mid | before | after | (left & right):
        mask |= a ^ b
    assert mask == 127
~~~
