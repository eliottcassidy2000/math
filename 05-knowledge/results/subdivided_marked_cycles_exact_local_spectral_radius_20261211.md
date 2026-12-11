# Exact lookahead thresholds for subdivided marked-cycle spectra

**2026-12-11 · PROVED** for the family and probe model below. No novelty or general reconstruction claim.

Take the non-dihedral masks A = 001011001101 and B = 001011010011 from the [C12 trace collision](gauss_smallest_marked_cycle_trace_collision_20261210.md). Stretch each original edge to g edges, g ≥ 1, marking only the original 1s. A radius-r decoration chooses a finite rooted simple graph from the radius-r marked neighborhood (including the center bit), attaches a fresh copy by one edge, and then forgets all marks. One can choose the empty decoration. The same rule operates everywhere, with no named origin or direction. Different copies do not interact except through the old cycle.

The **minimum radius at which any such rule separates the adjacency spectra** is exactly:

| Allowed attachment sites | Minimum radius |
| --- | ---: |
| Marked vertices only | g |
| Every vertex | ceil(g/2) |

In particular, no fixed-radius bank of such rules, even with arbitrarily large rooted gadgets and the complete spectrum of each decorated graph, reconstructs all binary cycles. This is a receptive-field lower bound, not an upper bound for general cycles. The pair is still non-dihedral: divide the cyclic sequence of positive gaps between marks by g to recover the base gap sequence, up to rotation and reversal.

## Below threshold: alphabet substitution, not approximate similarity

Write T(z) = [[z,-1],[1,0]]. For cyclic diagonal z_i and cycle off-diagonal −1, the determinant is the trace of the ordered product of T(z_i), minus 2. Eliminating each side gadget H changes its site's diagonal from x to x−χ_(H−root)/χ_H and contributes a factor χ_H. These are identities over rational functions, hence give polynomial identities after restoration of the factors.

Use a common orientation just for the proof. When 2r<g, partition the enlarged cycle into g-site cells of offsets −r through g−r−1 about each original vertex. No radius-r window centered in a cell sees an original vertex outside it. Every cell therefore carries the same ordered list of diagonals and gadget factors whenever its anchor bit agrees. For the mark-only model the same conclusion holds for r<g: a marked site sees no other mark, so all marked sites receive the same gadget and a cell can simply start at its anchor. Both cases produce two arbitrary determinant-one cell matrices U and V, with associated multiplicative factors. The base words have six bits of each type, so the total factors agree. Using blocks X=01, Y=10, the cyclic words are X²YXY² and X²Y²XY. Trace equality for arbitrary X,Y follows by expanding the squares via Cayley–Hamilton and using cyclic invariance. This proves the lower bounds simultaneously for all permitted gadget choices.

This is the substitution step from two-generator [SL₂ trace equivalence (Horowitz)](https://www.math.purdue.edu/~eremenko/Pdf/horowitz.pdf), applied here to a bounded-window preprocessing algorithm. It is complementary to [Session 212's cycle seam](../../session212/cycle-spectrum/PORTS-AND-GOLAY.md): closing the cycle here forgets ordering even after a local edit, rather than selecting a count. The loss is the dihedral gap order. A context that sees a second anchor can stop the transfer product factoring through the two-cell alphabet. Two externally named ports are outside this probe model.

## A common calculation for both upper bounds

Use u for the reduced diagonal at each old 0, v at a paired 1 (adjacent to a 1 before stretching), and w at an isolated 1. In A and B these diagonal words are respectively uuwuvvuuvvuw and uuwuvvuwuuvv. The two paired edges start at indices {4,8} and {4,10}. Let their common **squared** off-diagonal weight be t, with all other squared weights 1. The full-cycle determinant terms cancel in the difference because the two signed edge-weight products agree in the constructions. Put d=w−v and h=t−1. The difference, in order A minus B, is
```
Δ = uv d [2(w−u)−uv d] + h[−2u²v d+w²−u²]−u²h².
```
One exact coefficient certificate is to sum over edge matchings: a chosen edge supplies minus its squared weight, and each uncovered site supplies its diagonal. The following code expands the difference as a polynomial in u,v,w,t and groups it into the displayed expression (all cancellation is over the integers).

```python
from collections import Counter

def matching_terms(word, special):
    z = Counter()
    for m in range(1 << 12):
        nxt = ((m << 1) & 4095) | (m >> 11)
        if m & nxt:
            continue
        exposed = [word[j] for j in range(12) if not ((m | nxt) >> j & 1)]
        key = (*(exposed.count(a) for a in "uvw"), sum(m >> j & 1 for j in special))
        z[key] += (-1) ** m.bit_count()
    return z

a = matching_terms("uuwuvvuuvvuw", (4, 8))
a.subtract(matching_terms("uuwuvvuwuuvv", (4, 10)))
assert {k: c for k, c in a.items() if c} == {
    (2,3,1,0): 2, (2,2,2,0): -1, (2,1,1,1): -2, (1,2,1,0): -2,
    (1,1,2,0): 2, (0,0,2,0): -1, (2,4,0,0): -1, (2,2,0,1): 2,
    (2,0,0,2): -1, (2,0,0,1): 1, (0,0,2,1): 1,
}
```

### Mark-only probe at radius g

Attach a leaf to a mark with another mark at distance g, and a path with two new vertices to every other mark. Put P=P_(g−1), Q=P_(g−2), where the empty path polynomial is P_0=1, P_(−1)=0, and P_j=xP_(j−1)−P_(j−2). Eliminating the g−1 interior vertices of each interval contributes P and, for g≥2, subtracts Q/P on each endpoint diagonal and gives off-diagonal −1/P. This follows from the endpoint diagonal and off-diagonal cofactors of the tridiagonal path matrix; for g=1 it is just the original edge. Multiply the reduced 12-by-12 matrix by P, canceling its determinant scaling against the twelve interval factors. The resulting variables are
```
u=xP−2Q,   v=u−P/x,   w=u−Px/(x²−1),   t=1.
```
Restore the four leaf factors and two path factors, x⁴(x²−1)². Since d=−P/[x(x²−1)] and (w−u)/d=x², the exact characteristic-polynomial gap is
```
χ_A−χ_B=x²P²uv(2x²−uv).
```
The right side has degree 6g and leading coefficient −1 for g≥2 (degree 6 and leading coefficient +1 for g=1). The whole graphs have 12g+8 vertices. Newton's identities give the first trace difference at length 6g+8, with A−B equal to 6g+8 for g≥2 and −14 for g=1.

### All-site probe at radius ceil(g/2)

For g=1 use the preceding rule. For g≥2 put a leaf at each mark and additionally at each middle vertex of a g-edge interval with two marked endpoints: the one middle vertex if g is even, both if g is odd. To implement this without original-vertex labels, a site takes the extra leaf exactly when it is an unmarked interior midpoint (one of the two central positions when g is odd) of a length-g segment with both ends marked. The required segment is contained in its radius-ceil(g/2) neighborhood. The minimum mark spacing g makes every such segment an original interval. There are two special intervals per mask.

Let R be the determinant of the special g−1 interior path after eliminating its middle leaves; thus every interior diagonal is x except that the one or two middle diagonals are x−1/x. Multiply the reduced cycle matrix by P as before. Its regular off-diagonal is −1, and the special one is −P/R (the off-diagonal inverse cofactor of a path is 1). Thus h=(P/R)²−1=O(x⁻²) as x tends to positive infinity. Here u=xP−2Q, w=u−P/x and v=w−Pδ, where δ is the increment of the interior endpoint resolvent entry from the middle leaves. The special intervals are reflection-symmetric and each paired site is incident to exactly one of them. Before eliminating those leaves, the resolvent walk expansion gives
```
δ = x^(−2 floor(g/2)−1) (1+O(1/x)).
```
Indeed the first new closed walk starting at the interior endpoint travels to the unique nearest extra leaf and straight back. Its one-way length is floor(g/2). Therefore d=Pδ has leading term x⁻² for even g and x⁻¹ for odd g. Both u and v have leading term x^g and w−u=O(x^(g−2)). In Δ the strictly leading term is −u²v²d²: it has degree at infinity 4g−4 for even g or 4g−2 for odd g. For example the h u² v d term is O(x^(3g−4)) for even g or O(x^(3g−3)) for odd g; these exponents are strictly smaller, as are the remaining terms.

Let L be the total number of leaves (8 for even g, 10 for odd g). Restoring all determinant factors multiplies Δ by x^L (R/P)². In the graphs on 12g+L vertices, the first closed-walk difference is consequently at **8g+4** for even g or **8g+2** for odd g, with that many more walks in A. The proof uses no approximation for equality: a nonzero leading coefficient of the rational identity certifies inequality of the characteristic polynomials.

## Independent exact walk check

This propagates walks on the literal unweighted graphs without rational functions. The two rules were checked for g through 14.

```python
def graph(word, g, midpoints):
    n = 12*g
    bits = [int(word[i//g]) if i % g == 0 else 0 for i in range(n)]
    adj = [[] for _ in bits]
    def edge(i, j):
        adj[i].append(j)
        adj[j].append(i)
    def tail(i, k):
        for _ in range(k):
            j = len(adj)
            adj.append([])
            edge(i, j)
            i = j
    for i in range(n):
        edge(i, (i+1)%n)
    for i, b in enumerate(bits):
        if b:
            tail(i, 1 if midpoints or bits[(i+g)%n] or bits[(i-g)%n] else 2)
        j = i % g
        if (midpoints and j and max(j, g-j) == (g+1)//2
                and bits[i-j] and bits[(i-j+g)%n]):
            tail(i, 1)
    return adj

def exact_traces(adj, k):
    p = [0]*(k+1)
    for s in range(len(adj)):
        v = [int(i == s) for i in range(len(adj))]
        p[0] += 1
        for j in range(1, k+1):
            v = [sum(v[i] for i in ns) for ns in adj]
            p[j] += v[s]
    return p

for g in range(1, 15):
    for midpoint in (False, True) if g >= 2 else (False,):
        k = 8*g+(2 if g%2 else 4) if midpoint else 6*g+8
        a, b = [exact_traces(graph(w, g, midpoint), k)
                for w in ("001011001101", "001011010011")]
        assert [x-y for x, y in zip(a, b)] == [0]*k + [k if g >= 2 else -k]
```

**Boundary / next test.** All these separating decorations use trees, so the two members still share the same ordinary Ihara zeta function. The threshold is for this family, not for all collisions. The cheapest next test is to search for undilated pairs that match even the determinant with independent variables for all two-anchor site types. Matching the histogram of those site types alone would not suffice.
