# Seven labels are enough for two-site periodicity, and six can fail

**PROVED with a finite-exact graph certificate.** Consider [the three collision bits](RULE30-NIM-18.md#three-collision-bits-force-aperiodicity) read one tick at a time from a seven-site Rule 30 strip, with any exterior inputs. A fixed symbol map to seven labels can ensure that eventual periodicity of its output forces eventual periodicity at **the five sites from $-2$ through $2$**. Every symbol map to at most six labels admits a controlled strip with periodic output and at least six nonperiodic site traces. With only four labels, even **all seven traces** can be nonperiodic. This is a sharp threshold for recovering at least two periodic sites by symbol-by-symbol coarsening of this specific observation. It is not a restriction on arbitrary temporal encoders.

For the physical single-seed orbit, each of the three successful seven-label observations is nonperiodic, by the [two-site decoder](../rule30_two_spatial_columns_finite_rim_decoder_20261211.md). Counterexamples below seven labels use free exterior inputs.

## Pair graph and mergers

Number sites $-2,\ldots,4$ from the low bit and put $N(x)=a(x)a(x+1)$. The symbol is
$$
 f=(N(-2)\oplus N(1))+2N(-1)+4N(0).
$$
For a symbol map, take all ordered pairs of seven-bit states with equal mapped symbol and all simultaneous allowed one-step transitions between them. Let $D$ be the diagonal pairs. Let $A$ consist of the states reachable from $D$ and able to reach $D$. Define $m$ as the bitwise OR of the XOR discrepancies over $A$. Here is the complete necessary bank of tests.

| Merged symbols, all others separate | $m$ | Number of sites that can differ |
|---|---:|---:|
| Any one of $(3,5),(4,7),(5,7)$ | 96 | 2 |
| Any one of $(2,3),(3,7),(4,5),(6,7)$ | 123 | 6 |
| Any other single pair | 127 | 7 |
| Both $(3,5)$ and $(4,7)$ | 127 | 7 |

For the first row the low five bits always agree. Suppose an infinite controlled trajectory has a mapped tail of period $p$. In every 129 consecutive samples at spacing $p$, some full seven-bit state repeats. A lag $qp$ with $1\le q\le128$ thus gives infinitely many equalities. Compare the trajectory with this translate. From the first equality onward every paired state lies between two diagonal states, hence belongs to $A$. The first five traces have period $qp$ on that tail.

For the other rows the mask is a constructive witness. All diagonal states are mutually reachable by the checker below. Each differing bit can therefore be witnessed along a paired loop based at the same diagonal state. Concatenate finitely many loops to cover all differing bits. The two resulting paths start and end at the same strip state, have the same duration $d$ and emit the same mapped word. At every return choose either path according to a non-eventually-periodic binary sequence, for example the indicator of powers of two. The output is periodic with period $d$. For each differing site one phase modulo $d$ reads the choices up to complement. Its trace cannot be eventually periodic.

Additional identifications preserve every witness. A partition into at most six classes must merge a pair outside the first row or merge both disjoint first-row pairs in the last row. Indeed two intersecting first-row pairs force their third pair by transitivity. For four classes, avoiding every single merger with mask 127 would already require five different classes on symbols $0,1,2,4,6$.

## Replay

The only arithmetic here is on seven-bit words. Run with Python 3 and assertions enabled.

~~~python
from itertools import combinations

def symbol(z):
    m = z & (z >> 1)
    return (m & 6) | ((m ^ (m >> 3)) & 1)

def reach(G, starts):
    reached, stack = set(starts), list(starts)
    while stack:
        for v in G[stack.pop()]:
            if v not in reached:
                reached.add(v)
                stack.append(v)
    return reached

V = range(128)
out = {z: {((2*z+l) ^ (z | (z >> 1) | (r << 6))) & 127
           for l in (0,1) for r in (0,1)} for z in V}
back = {z: {u for u in V if z in out[u]} for z in V}
assert len(reach(out, [0]) & reach(back, [0])) == 128
D = {(z,z) for z in V}

def ambiguity(*pairs):
    labels = list(range(8))
    for i,j in pairs:
        labels[j] = i
    f = [labels[symbol(z)] for z in V]
    G = {(a,b): {(u,v) for u in out[a] for v in out[b] if f[u] == f[v]}
         for a in V for b in V if f[a] == f[b]}
    R = {z: set() for z in G}
    for z in G:
        for u in G[z]:
            R[u].add(z)
    mask = 0
    for a,b in reach(G,D) & reach(R,D):
        mask |= a ^ b
    return mask

for pair in combinations(range(8), 2):
    expected = 127
    if pair in [(3,5), (4,7), (5,7)]:
        expected = 96
    if pair in [(2,3), (3,7), (4,5), (6,7)]:
        expected = 123
    assert ambiguity(pair) == expected
assert ambiguity((3,5), (4,7)) == 127
~~~
