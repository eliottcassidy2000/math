# The first 25 square-sum graphs: seam switches and the exact degree cutoff

Companion to the [first-42 atlas](https://github.com/eliottcassidy2000/numerology/blob/main/atlas/first-42-exact-arithmetic-geometric-cross-index.md). Here n is the number of vertices, not a tournament path count. Let S_n contain 1 through n with edges ab when a+b is a square and a≠b.

## A four-terminal seam at 24 and 25

The first nontrivial Hamilton-path sizes through 25 are 15,16,17,23,25, with undirected path counts 1,1,1,3,10. The first three endpoint pairs are (8,9),(8,16),(16,17). At 23 the three pairs are (2,18),(9,18),(18,22). The new vertex 24 attaches to 1 and 12, and 25 to 11 and 24. The port lists are computed using the actual square sums, not by labeling any free edge a seam.

For a missing edge xy, write B(x,y) for the spanning paths in S_23 + xy that **use** xy. Equivalently, cut the marked edge and retain two disjoint paths covering S_23, with x and y the designated ends of different paths. For a proposed two-vertex ear, the two terminal covers, not the old Hamilton-path count, are the correct invariant.

| marked edge | other ends when 18 is fixed | count |
|---|---|---:|
| 1–12 | none | 0 |
| 1–11 | 3,8,10,23 | 4 |
| 11–12 | 2,4,9,11,13,22 | 6 |

18 is the unique leaf throughout these three sizes, hence always an endpoint. For S_24 an endpoint at 24 would require a Hamilton path of S_23 ending at 1 or 12; none exists. The internal-24 case contracts to B(1,12), also empty. For S_25 an endpoint at 25 would require a path of S_24. With 25 internal, an endpoint at 24 requires a Hamilton path in S_23 ending at 11, again absent. All remaining cases use 11–25–24–j for j in {1,12}; contracting gives the disjoint classes of sizes four and six.

## Why the transition from a tree to cycle choices starts at 15

For each square k² the edges are the matching of the partial involution i↦k²−i. Composing two square reflections yields a translation, not another reflection. In a closed even walk the alternating sum of square labels is zero, whereas in a closed odd walk it gives twice the marked starting vertex. This is the exact affine connection with the marked Collatz-table receipts, not an implication about descent.

The cycle rank E−n+C is zero through 14 and one at 15; its first circuit is 1–3–6–10–15–1. At 19 the core first becomes a theta, with three routes between 1 and 6 of lengths 2,3,4 (via 3; via 15,10; via 8,17,19). Pairwise unions have lengths 5,6,7, and XOR of any two gives the third. In particular there are three nonzero cycle choices but only two independent bits. This supplies a square-sum instance of the prior spherical-cycle reconstruction and the triangle gluing analogy, without identifying the theta to Petersen or the paths to directed tournament paths. The exact path bank below is the relative-boundary version of that cycle register: for fixed ends a,b start with their tree path and add all fundamental cycles over F₂. Keep full integer degrees and the connectedness test. Parity alone would retain disconnected unions.

## Exact end of the low-degree regime (all d)

For d≥0 put t=d+1 and r=floor(t/(2−√2)). The **last** n at which S_n has a vertex of degree at most d is
`N_d = 2r(r+2)`.
It is witnessed by vertex i=2r²; at n=N_d+1 all vertices have degree at least d+1. Thus the last isolated vertex, leaf, and degree-two vertex occur at n=6,30,70, respectively. This explains the appearance of 18 as a persistent leaf through 30 and puts a sharp finite limit on the literal forced-degree-two ear mechanism.

Proof: the degree at i is floor√(i+n)−floor√i, minus 1 if 2i is a square. In the diagonal-deletion case i=2s², the bound degree≤d is n≤(floor(√2 s)+t+1)²−2s²−1. To have n≥i requires (2−√2)s≤t. The bound is increasing across eligible s: in a unit step the first square grows at least 2(floor(√2 s)+t+1)+1, and the second grows by 4s+2. The old first root is at least 2s+1, so the difference is positive. At s=r, floor(√2r)=2r−t, giving N_d. 

Without deletion, write k=floor√i. Then n≤(k+t)²−i−1 and i≥k², so k≤K=floor((1+√2)t). The largest possible n on this branch is bounded by m²−K²−1 for m=K+t. Write K=m/√2−e with 0<e<1−1/√2, by substituting K=(1+√2)t−δ, 0<δ<1. Hence the nondeletion bound is below m²/2+(√2−1)m−1. But r=floor(m/2), and N_d equals m²/2+2m for even m, or m²/2+m−3/2 for odd m. Both exceed that bound since m≥3. The difference is why deleting the diagonal changes the *last* low-degree size, not just the local count.

This is a square-root companion to the guarded Fibonacci/Zeckendorf address: the same kind of irrational cut gives a lossless finite integer test, but the cut here has slope 2−√2. It is not a Fibonacci identity. The independent Euler/XOR cycle register, the marked affine reflection composition, and the irrational cutoff are three distinct mechanisms.

## Reproducer (Python 3.10+)

```python
def square_edges(n):
    from math import isqrt
    return [(a,b) for a in range(1,n+1) for b in range(a+1,n+1)
            if isqrt(a+b)**2==a+b]

def boundary_bank(n, edges):
    # A tree plus the fundamental circuits of non-tree edges.
    adj=[[] for _ in range(n+1)]
    for i,(u,v) in enumerate(edges):
        adj[u].append((v,i)); adj[v].append((u,i))
    root={1:0}
    stack=[1]
    tree=set()
    while stack:
        u=stack.pop()
        for v,i in adj[u]:
            if v not in root:
                root[v]=root[u]^(1<<i)
                stack.append(v)
                tree.add(i)
    if len(root)!=n:
        return []
    cycles=[0]
    for i,(u,v) in enumerate(edges):
        if i not in tree:
            generator=root[u]^root[v]^(1<<i)
            cycles += [c^generator for c in cycles]
    witnesses=[]
    for a in range(1,n+1):
        for b in range(a+1,n+1):
            for c in cycles:
                mask=root[a]^root[b]^c
                if mask.bit_count()!=n-1: continue
                nb=[[] for _ in range(n+1)]
                for i,(u,v) in enumerate(edges):
                    if (mask>>i)&1:
                        nb[u].append(v); nb[v].append(u)
                if any(len(nb[i])!=(1 if i in (a,b) else 2) for i in range(1,n+1)): continue
                path=[a]
                while path[-1]!=b:
                    path.append(next(v for v in nb[path[-1]] if len(path)==1 or v!=path[-2]))
                if len(path)==n:
                    witnesses.append((a,b,mask,path))
    return witnesses

for n in range(2,26):
    E=square_edges(n)
    print(n,len(E),[(a,b) for a,b,_,_ in boundary_bank(n,E)])
E=square_edges(23)
for u,v in [(1,12),(1,11),(11,12)]:
    e=tuple(sorted((u,v)))
    assert e not in E
    print(e,[(a,b) for a,b,M,_ in boundary_bank(23,E+[e]) if M>>len(E)&1])

```
