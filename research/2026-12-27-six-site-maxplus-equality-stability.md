# Six-site max-plus certificate: equality and stability

## Occupancy theorem

Let x_i in {0,1}, with finite support on the integer line. Write

    F6(x) = sum_{1<=j-i<=6} (2-(j-i)/2) x_i x_j,
    S(x) = (25/12) sum x_i - F6(x).

Then S>=0. Equality holds precisely for a union of consecutive six-site
intervals with at least six vacant sites between successive intervals.
Moreover one can delete at most 1680 S occupied sites so that the remainder
is such a union (including the empty union).

Proof: pad by six zeros, start the last-six-bit register at 0, and update
t=(2s+b) mod 64 for appended bit b. In units of 1/12 the increment of
F6-25|x|/12 is W(s,b)=b(-25+sum_{d=1}^6 (24-6d)bit_{d-1}(s)).
The following integer potential has W<=P(t)-P(s) on all 128 arcs:

    P = [32,7,7,0,7,0,0,5,7,0,0,0,0,0,5,16,7,0,0,0,0,0,0,5,0,0,0,0,5,0,16,27,32,0,0,0,0,0,0,0,7,0,0,0,0,0,5,10,32,0,0,0,7,0,0,0,32,0,7,0,32,7,32,32]

With the right padding, the path starts and ends at state 0. The sum of
nonnegative integral arc slacks is exactly 12 S. The tight subgraph has
59 arcs. Its only strongly connected component containing a cycle consists
of states 0,1,3,7,15,31,63,62,60,56,48,32. Its internal arcs are the 0-loop
and the indicated 12-cycle returning to 0. The latter appends 111111000000.

For clarity, the following complete finite certificate independently
checks every claim about the register. No numerical approximation enters.

```python
P=[32,7,7,0,7,0,0,5,7,0,0,0,0,0,5,16,7,0,0,0,0,0,0,5,0,0,0,0,5,0,16,27,32,0,0,0,0,0,0,0,7,0,0,0,0,0,5,10,32,0,0,0,7,0,0,0,32,0,7,0,32,7,32,32]
A=[[] for _ in range(64)]
for s in range(64):
    for b in (0,1):
        t=(2*s+b)%64
        W=b*(-25+sum((24-6*d)*((s>>(d-1))&1) for d in range(1,7)))
        assert W<=P[t]-P[s]
        if W==P[t]-P[s]:
            A[s].append((t,b))
assert sum(map(len,A))==59
R=[]
for s in range(64):
    seen={s}; stack=[s]
    while stack:
        for t,b in A[stack.pop()]:
            if t not in seen:
                seen.add(t); stack.append(t)
    R.append(seen)
C=[0,1,3,7,15,31,63,62,60,56,48,32]
for s in range(64):
    K={t for t in R[s] if s in R[t]}
    assert K==(set(C) if s in C else {s})
    if s not in C: assert all(t!=s for t,b in A[s])
assert {(s,t,b) for s in C for t,b in A[s] if t in C}==(
    {(0,0,0)}|{(C[i],C[(i+1)%12],int(i<6)) for i in range(12)})
```

A zero-slack padded path therefore consists only of the 0-loop and full
12-cycles, proving the equality characterization. More generally let k be
the number of positive-slack arcs. Then k<=12S. Cut the path at these arcs.
Each remaining tight segment meets the cyclic component in at most one
contiguous stretch, since returning after leaving would merge components.
All other states are singleton acyclic components. There are at most 53
arcs not internal to the cyclic component in any such segment. Keep only
the occupied sites on complete 12-cycles; the incomplete initial and final
cycles together contain at most 12 occupied sites. Thus for k>=1 at most
k+65(k+1)<=131k<=140k occupied sites need be removed. Distinct complete
cycles are separated by at least their six mandatory zeros. The k=0 case
needs no removal. This proves the claimed bound.

## Ordered graph consequence

Let G be an arbitrary simple graph on [r] with its fixed order. Define
F(G)=sum_{uv in E,u<v}(2-(v-u)/2). Suppose deleting m vertices (without
renumbering the remaining labels) eliminates every induced three-vertex
path whose largest and smallest labels differ by at most six. Then

    F(G) <= 25r/12+18m.

If F(G)>=25r/12-E for E>=0, one may delete at most

    m + 1680(E+18m)

vertices to leave an induced disjoint union of complete six-vertex graphs,
each on six consecutive ORIGINAL labels. This is a stability result in
the original order, not only after a free relabeling.

Proof: greedily scan remaining vertices, assigning a fresh color if no
neighbor among the preceding six labels, otherwise the color of a recent
neighbor. Those neighbors must mutually be adjacent (else a prohibited
induced path), so by induction have one color. Every other recent vertex
with that same color is adjacent to the new vertex, because it and the
chosen neighbor would otherwise form a prohibited induced path. Hence
for every pair of remaining labels within distance six, adjacency is
exactly equality of colors. Apply the occupancy theorem to each color
indicator (deleted sites counted as zeros). Let S be the sum of those
nonnegative slacks. Let L=sum_{uv in E, v-u>=7}((v-u)/2-2)>=0.
The total contribution from distance-at-most-six edges touching deleted
sites has absolute value at most 18m (each vertex has at most twelve
contacts, each of magnitude at most 3/2). Consequently

    F(G) <= 25(r-m)/12 - S +18m-L,
    S+L <= E+18m.

Delete at most 1680S color sites by keeping full register cycles. Surviving
colors are unions of six consecutive labels; different blocks have no
cross edge of distance at most six (same-color distinct blocks are
separated by six zeros, distinct colors cannot touch by an edge).
Every remaining long cross edge costs at least 3/2 in L. Delete the entire
two blocks incident to each such edge, at most 12 vertices per edge, hence
at most 8L additional vertices. This gives the asserted bound.

## Transfer to matching-based balanced return bounds

For an order with r rows paired to columns by a perfect matching, apply
the graph theorem to the graph of reciprocal off-diagonal contacts. In
the balanced-return proof the benefit after subtracting permutation
displacement is F(G); the local failed-minor estimates remove O(sqrt(r))
labels to eliminate span-six induced paths. Whenever the remaining error
terms give F(G)>=25r/12-O(eta*r+sqrt(r)), the conclusion is an induced
disjoint union of six-site complete reciprocal blocks after
O(eta*r+sqrt(r)) paired-label deletions. This isolates the required
stability input from the matching/minor bound. The hypothesis on F(G)
must be established for the matching chosen; the graph certificate alone
does not constrain unilateral cross contacts or assert an exact finite-r
minimum of the balanced-return ratio.

The important distinction is that the maximum mean cycle calculation
not only supplies 25/12; its unique recurrent tight component supplies
the complete ordered equality language and a linear defect-to-deletion
repair bound. The finite-state witness is stronger than a numerical
asymptotic occupancy estimate.
