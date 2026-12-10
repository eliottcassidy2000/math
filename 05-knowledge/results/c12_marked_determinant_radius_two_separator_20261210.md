# A radius-two mark splits the C12 determinant twins

**2026-12-10. FINITE-EXACT** for the stated two masks and the stated decoration. The graph operation uses no origin or orientation.

The smallest full marked-cycle determinant collision recorded in
[Gauss's C12 note](gauss_smallest_marked_cycle_trace_collision_20261210.md)
is the pair
```
001011001101
001011010011
```
Its determinant equality makes the pair blind to **every uniform rooted decoration**, not merely to one leaf. Here a local rule supplies the missing bit. At a marked vertex, inspect the two vertices at cyclic distance two. Attach a path of **two new vertices** if neither is marked, and a **single leaf** otherwise. Both masks use the longer gadget twice and the shorter gadget four times. Their resulting graphs each have 20 vertices. In the stated order their adjacency characteristic-polynomial difference is
$$x^4(x^2-1)(x^2-3)(x^2-6).$$
Consequently their ordinary closed-walk counts agree through length nine and the second graph has exactly ten more closed walks of length ten. They remain indistinguishable by the ordinary unmarked Ihara zeta function: both still have only the 12-cycle after pruning leaves. This local experiment is a separator for this pair, not a reconstruction theorem for all masks.

The two longer gadgets land at zero-based positions $\{5,8\}$ and $\{10,11\}$, respectively. A leaf substitutes $x-1/x$ for the cycle diagonal at its attachment. A two-vertex path substitutes $x-x/(x^2-1)$. Multiply the cycle determinant after substitution by $x^4(x^2-1)^2$ to clear the four leaf blocks and two path blocks. The continuant from [the C13 note](c13_homometric_pendant_spectrum_20261210.md) now evaluates this in linear arithmetic work at a given nonsingular value of $x$. Equality of uniform-decorated polynomials corresponds to using the same substitution at all six marks; the two-valued local rule does not factor through that quotient.

## Integer replay without rational substitutions

This uses the literal decorated graphs, computes the first 20 traces by walk propagation, and then uses Newton's identities. In the coefficient array, index $i$ stores the coefficient of $x^{20-i}$.

```python
def decorated(w):
    a = list(map(int, w))
    n = len(a)
    adj = [[] for _ in a]
    def edge(i, j):
        adj[i].append(j)
        adj[j].append(i)
    for i in range(n):
        edge(i, (i+1) % n)
    for i, marked in enumerate(a):
        if marked:
            j = len(adj)
            adj.append([])
            edge(i, j)
            if not (a[(i-2) % n] or a[(i+2) % n]):
                adj.append([])
                edge(j, j+1)
    return adj

def char_and_traces(adj):
    n = len(adj)
    p = [n] + [0]*n
    for s in range(n):
        v = [int(i == s) for i in range(n)]
        for k in range(1, n+1):
            v = [sum(v[j] for j in nbr) for nbr in adj]
            p[k] += v[s]
    c = [1]
    for k in range(1, n+1):
        num = -sum(c[k-j]*p[j] for j in range(1, k+1))
        assert num % k == 0
        c.append(num//k)
    return c, p

a, b = [char_and_traces(decorated(w)) for w in
        ("001011001101", "001011010011")]
d = {20-i: x-y for i, (x,y) in enumerate(zip(a[0], b[0])) if x != y}
assert d == {10: 1, 8: -10, 6: 27, 4: -18}
assert [x-y for x,y in zip(a[1][:11], b[1][:11])] == [0]*10 + [-10]
```

**Next test.** Classify finite-radius decoration rules that break hidden block reversal. A single pair shows that uniform gadgets lose information, and that one contextual bit can recover a distinction. It does not say how many bits, or how much radius, suffices across trace-equivalent binary cycles.
