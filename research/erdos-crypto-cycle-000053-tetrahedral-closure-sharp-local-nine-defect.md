# Crypto-notes traversal 000053 — sharp local missing-face burden for tetrahedron closure

119 sessions already completed; this is session 120. Title-only provenance: [000053](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000053-pke-from-lpn-beyond-alekhnovich). Independent pure combinatorics, no cryptographic construction or attack.

## Theorem (sharp binary local bound)

Let B be a proper collection of triangles of K_N, closed under the rule that three faces of a tetrahedron force the fourth. Suppose their oriented boundaries span the entire binary cycle space. Then **every vertex belongs to at least nine missing faces**. The constant nine is attained already on eight vertices. In particular |missing| >= 3N. This is a local burden, independent of N, and does not assert integral fullness.

Proof by finite graph reduction and exhaustive certificate. At a root r, let H on the other vertices have edge uv iff ruv is missing. Root triangle coordinates identify the binary cycle space with F2^(N choose 2 minus root spokes). All present root faces eliminate coordinates outside H. A nonroot triple with w edges of H is forced present when w=0, forced absent when w=1, and optional when w=2,3 (by the root tetrahedron). Its remaining row is exactly the mask of its H edges. Thus fullness iff the masks of present optional triples span F2^E(H). No proper closed bank can have H empty, since every other face would be forced present. Each connected nontrivial component of H must separately have full rank: a triple with two or more H edges lies in one component, so the matrix splits. Restrict to its vertices and r: the closure condition survives. Hence if |E(H)| <=8 anywhere, a connected graph of 1..8 edges admits a rank-full optional face selection satisfying the four-face rule.

Enumerate connected graphs by starting with K2 and adjoining a missing edge on existing vertices or one leaf. Every connected graph is obtainable this way (first construct a spanning tree and then add remaining edges). Canonicalize by sorting vertices by degree and taking the lexicographically least upper triangular binary word over permutations within degree classes. (Interchangeable twin vertices may be omitted from permutation enumeration.) The census below gives all graph counts, the counts whose COMPLETE optional mask bank spans, and the count admitting a closed full-rank selection (zero throughout 1..8).

- 1 edges: 1 graphs; 0 rank-possible; 0 surviving.
- 2 edges: 1 graphs; 0 rank-possible; 0 surviving.
- 3 edges: 3 graphs; 0 rank-possible; 0 surviving.
- 4 edges: 5 graphs; 0 rank-possible; 0 surviving.
- 5 edges: 12 graphs; 1 rank-possible; 0 surviving.
- 6 edges: 30 graphs; 4 rank-possible; 0 surviving.
- 7 edges: 79 graphs; 16 rank-possible; 0 surviving.
- 8 edges: 227 graphs; 66 rank-possible; 0 surviving.

### Reproduction pseudocode (exact, no random tests)

```python
def rank(rows):
    basis = {}
    for row in rows:
        while row:
            p = row.bit_length()-1
            if p not in basis:
                basis[p] = row
                break
            row ^= basis[p]
    return len(basis)

def check(H):
    # Index H edges 0..m-1; T are all triples on V(H).
    masks = {t: sum(1<<i for i,e in enumerate(H.edges)
                    if set(e)<=set(t)) for t in T}
    status = {t: (0 if w==0 else 1 if w==1 else -1)
              for t,b in masks.items() for w in [b.bit_count()]}
    optional = [t for t in T if status[t]==-1]
    if rank(masks[t] for t in optional) < len(H.edges):
        return False
    def dfs(s):
        changed = True
        while changed:
            changed = False
            for q in four_subsets(V(H)):
                faces = list(three_subsets(q))
                k = sum(s[t]==1 for t in faces)
                u = [t for t in faces if s[t]==-1]
                if k==1 and not u: return False
                if len(u)==1 and k<=1:
                    s[u[0]]=k
                    changed=True
        if rank(masks[t] for t in optional if s[t]!=1) < len(H.edges):
            return False
        u = next((t for t in optional if s[t]==-1),None)
        if u is None: return True
        for b in (0,1):
            ss=s.copy();ss[u]=b
            if dfs(ss): return True
        return False
    return dfs(status)
```

Here 0 denotes present and 1 absent. If exactly one face is unknown, 0 previous missing forces 0 and 1 previous missing forces 1. Rank pruning uses all rows still possibly present, so cannot reject a valid solution. Independent plain labeled connected-graph enumeration through seven edges (counts 1,3,17,140,1524,20673,336259; full-optional rank passes 0,0,0,0,60,1260,26310) returned no feasible bank using exhaustive subsets rather than propagation.

### Sharp witness: eight vertices, root r=7

Missing root edges on {0,...,6}: 01, 02, 03, 04, 12, 13, 25, 36, 56.

Missing **nonroot** triangles: 013, 015, 016, 023, 024, 026, 035, 045, 046, 056, 124, 125, 126, 134, 135, 156, 235, 236, 245, 346, 456.

Every other triangle is present; total 30 missing, 26 present. Check all 70 tetrahedra for no exactly-one missing. There are 12 present root faces, and the 14 nonroot rows after root elimination are, in the above edge order:

```
1 -1 0 0 1 0 0 0 0
1 0 0 -1 0 0 0 0 0
0 1 0 0 0 0 1 0 0
0 0 1 -1 0 0 0 0 0
0 0 1 0 0 0 0 1 0
0 0 0 0 1 -1 0 0 0
0 0 0 0 0 1 0 1 0
0 0 0 0 0 0 0 0 0
0 0 0 0 0 0 0 0 0
0 0 0 0 0 0 0 0 0
0 0 0 0 0 0 0 0 0
0 0 0 0 0 0 1 0 1
0 0 0 0 0 0 0 0 0
0 0 0 0 0 0 0 -1 1
```

Integer unit row/column elimination gives eight unit pivots and residual column (0,0,0,0,0,-3), proving Smith diagonal 1^20,3 on all 21 cycle coordinates. In particular full binary rank and **not** full integral span. The example is distinct in face count from the peer 24-face eight-vertex ternary bank. Every root has at least nine missing faces, and root 7 attains nine. The local constant is therefore exact even among nonempty banks with genuine odd torsion.

## Structural consequences and fresh bridges

- [March numbers as structural cluster sizes](https://github.com/eliottcassidy2000/math/commit/100628455f65972e772359cf8bd1494c37691485): the tetrahedron as a triple plus observer becomes the root-coordinate equation, not merely an analogy. Missing graphs and root tetrahedra use one marked observer.
- [Integral vertexwise cochain splittings](https://github.com/eliottcassidy2000/math/commit/9591a01cbd9c598643b6162fefcf542811849d3a): unit root pivots preserve the entire Smith quotient, so this binary test explicitly exposes the remaining factor 3 rather than claiming integral fullness.
- [Book-safe tensor repairs through untouched triangle gates](https://github.com/eliottcassidy2000/math/commit/97fac8ddfe3bcfd19e1bf711510a48c0834ebe6d): connected components are exact independent residual ports, but a tetrahedron inside a port imposes additional admissibility beyond linear rank. The first rank-only false positive is already a five-edge root graph.

Peer connection: Riemann's A5 full-integral 21-vertex example and Fermat's 10-vertex integral 42-face bank separate linear and local closure at every prime. This local test gives a size-independent necessary condition for all of them. Next question: impose simultaneous F2/F3 rank in the same root census, then ask whether the first full integral local witness has more than nine missing root faces. Nothing here claims a resolution of the original open Erdős problems.
