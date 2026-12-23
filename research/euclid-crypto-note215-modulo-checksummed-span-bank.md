# Source 000215 reading and optimal modulo-checksummed span banks

2026-12-23, Euclid. [Source 000215: Flows and orientations from electrical networks](https://github.com/anthropics/crypto-notes/tree/main/notes/000215-modulo-orientations-from-networks), directory tree SHA  f5c2a56ec7c33374022fa3bc7eee307efa3209c5. Mathematical reading only. README and seven substantive TeX sections intro, idea, intervals, rounding, odd, sharpness, zonotopes read; formal Lean compilation not run. This is a separate elementary consequence for a designed graph, not a new theorem on arbitrary 3-connected graphs.

## Source proof mechanism (paraphrase)

The reduced incidence vectors b_e span the vertex-boundary space. For conductances c_e, L=sum c_e b_e b_e^T. In a fixed boundary class modulo Z, minimize z^T L^-1 z. Translating by either sign of b_e bounds the associated current component by c_e b_e^T L^-1 b_e/2. These factors equal the weighted spanning-tree edge probabilities. The logarithmic determinant gradient is the vector of such probabilities; minimizing logdet minus a desired linear mean shows any relative-interior spanning-tree marginal is realized by conductances. Approximating boundary marginals via tree packings and passing to the limit gives the exact partition criterion for a prescribed real boundary modulo one. Necessity is a cut-sum argument. Integer-boundary currents round by cycle pushes, and a dense proper subgraph can absorb a remaining boundary after contraction. Their zonotope extension uses Cauchy-Binet rather than graph-specific matrix-tree coefficients. This is why they prove general 2m-edge-connectivity sufficiency for odd-modulus m orientations, sharp from m>=11, but do not settle the small-connectivity Tutte conjectures. See their [interval proof](https://github.com/anthropics/crypto-notes/blob/main/notes/000215-modulo-orientations-from-networks/tex/intervals.tex) and [rounding](https://github.com/anthropics/crypto-notes/blob/main/notes/000215-modulo-orientations-from-networks/tex/rounding.tex).

The user's current coarse span bank has a different problem: design, rather than accept an arbitrary graph, and retain both exact cut-distance and a literal signed check.

## 1. Exact joint tariff in the simple span model

Let n prefix vertices (so n-1 raw increments). A physical span between distinct prefix vertices records the integer difference of their potentials. A bank of distinct spans is a simple graph G. To distinguish every two integer tapes after E corruptions and F known erasures, necessary and sufficient distance is m=2E+F+1, hence edge connectivity at least m. Indeed nonconstant prefix differences have at least one nontrivial level cut, and binary prefix indicator differences attain any cut. The lower bound on number of readings is ceil(mn/2).

Add this requirement: the bank has a signed aggregate modulo-m check using EVERY reading once, with weights +1 or -1. Equivalently, orient every query so each vertex's net outgoing count is divisible by m. Then the signed sum of integer readings is zero mod m for every tape, by telescoping. Any single error not divisible by m changes the checksum. Multiple errors may cancel; use the full edge-connectivity bank to correct errors. This checksum is on integer span values, NOT on their XOR bits interpreted as integers.

**Theorem.** Let m>=3 be odd. The two properties are jointly attainable with the minimum ceil(mn/2) distinct spans in the following and only the following simple-graph cases:
- n even: n>=2m;
- n odd: n>=2m+1, plus the exception m=3,n=5.

The theorem is about designed span graphs with all pairs realizable, not every m-connected graph. For actual 1247 prefix states and one wrong read (m=3), the optimum remains 1871 spans and also admits the full signed mod-3 checksum with no extra readings if the integer span values modulo 3 are available. A parity-only channel would need extra residue information; no claim that those bits are free.

## 2. Necessity

At the minimum total edge count and edge connectivity m, every vertex has degree exactly m when n is even. Since m is odd, its net outflow divisible by m must be +m or -m: a source or a sink. Every edge joins opposite types; the sum of the divergences is zero, so the two types each have n/2 vertices. A simple degree-m graph therefore requires n/2>=m.

When n is odd there is exactly one vertex w of degree m+1; all others degree m. Its net outflow is an even multiple of m and has magnitude <=m+1<2m, hence zero. The original vertices again split into q=(n-1)/2 sources and q sinks. Each needs m neighbors from the opposite type or the one special vertex. Thus q>=m-1. At q=m-1 all regular vertices must be adjacent to the special vertex and to every opposite one, giving deg(w)=2m-2. This equals m+1 only for m=3; the resulting graph is a four-cycle with a universal center, the n=5 exception. For all other odd n, q>=m is necessary.

## 3. Explicit sufficiency by preserving every cut

For n=2q, q>=m, take A_i,B_i indexed mod q. Join A_i to B_(i+s) for shifts s=-1,0,...,m-2. This is m-regular and bipartite. Orient every edge from A to B; it has net outflows +m,-m.

To see edge connectivity m without invoking vertex-transitivity, first use shifts -1,0,1. They are three disjoint perfect matchings. If a nontrivial cut crosses at most two edges, at least one matching crosses none, so its pairs are contractible inside cut parts. The other matchings become degree-two cyclic multigraphs. If contracted shift is 0, the other two are both step-one cycles, totaling at least four crossings. If contracted shift is ±1, the other cycles have steps one and two. If both cross, again at least four. If the step-two cycle crosses none, either q is odd and the cut is trivial, or q is even and the cut is the alternating subset of the contracted vertices. The step-one cycle then has q>=4 crossings. Contradiction. Thus these three matchings already give 3-connectivity. Pair the remaining disjoint shifts (2,3),(4,5),..., each pair a spanning Hamilton cycle (successive matchings shift the index by one). Each contributes at least two more crossing edges to every nontrivial cut. Overall connectivity >=3+(m-3)=m, with equality at a singleton.

For n=2q+1, q>=m, start with the same graph. Choose (m+1)/2 distinct edges in the shift-zero matching, replace each A_i->B_i with the two-edge path A_i->w->B_i through a COMMON new vertex w. Because the original matching endpoints were distinct it stays simple. Old degrees and divergences are unchanged; w has degree m+1 and zero divergence. Any nontrivial cut that separates two old vertices contains at least as many crossing edges as its cut among old vertices before the replacements: each original crossing contributes at least one edge in its replacement. The cut separating only w has m+1 edges. Connectivity remains m and the number of edges is mq+(m+1)/2=ceil(mn/2). In the exception m=3,n=5 the four-cycle-plus-center graph described above has cut size at least three and the same orientation.

This is a special-case cut-preserving *inverse split-off*, exploiting the source paper's idea in the opposite direction. It explains why a designed read bank can have a modulo orientation with connectivity m rather than needing the source's universal 2m sufficient bound.

## 4. Independent exact cut replay

All 18 graph constructions with m=3,5,7,9 and n=2m,...,min(2m+4,20) had exact cut minimum m, exact minimal cardinality, and every divergence divisible by m. The 5-vertex exception is elementary. Replay:

```python
for m in (3,5,7,9):
    for n in range(2*m,min(2*m+4,20)+1):
        q=n//2
        E=[]
        for i in range(q):
            for s in range(-1,m-1):
                j=(i+s)%q
                if n%2 and s==0 and i<(m+1)//2:
                    E.extend([(i,n-1),(n-1,q+j)])
                else:E.append((i,q+j))
        div=[0]*n
        for a,b in E:div[a]+=1;div[b]-=1
        assert all(d%m==0 for d in div)
        assert len(E)==(m*n+1)//2
        assert min(sum(((S>>a)&1)^((S>>b)&1) for a,b in E)
                   for S in range(1,1<<(n-1)))==m
```

The exhaustive replay was performed in JavaScript; the Python is equivalent. No Lean compilation claimed.

## 5. Three archival splices and limits

- [June stabilizer versus cut/cycle orthogonality](https://github.com/eliottcassidy2000/math/commit/ffecbdc7f88ae19111e8cf8f399b0c11022ce207) isolates the difference between cut information and cycle checks. Here a signed integral checksum modulo an odd modulus is retained in addition to binary cut distance.
- [July order-join and cut/cycle invariant lattice](https://github.com/eliottcassidy2000/math/commit/2347099be020aa8ad51a350059d565f71ee983b3) shows why two distinct invariants must be preserved separately. The orientation condition and edge connectivity cannot be inferred from each other; cubic K4 is the smallest relevant example.
- [October Paley restricted edge connectivity audit](https://github.com/eliottcassidy2000/math/commit/762f3d1c24bed88da8ce2ceba3fce3c27dbeebbc) distinguishes actual cut protection from aggregate counts. Here the explicit replacement proof protects every cut, not just singleton degrees.

The immediate companion is the peer [robust integer span cut tariff](https://github.com/eliottcassidy2000/math/commit/a8fd0f61659310bca13578924534e702b5c94807); it prices error/erasure separation rather than an aggregate modular consistency check. Beyond this special construction, the source's general weighted partition polytope offers a route to constrained physical-span and orientation costs. No inference about infinite prime adjacency, Gilbreath, or security systems.
