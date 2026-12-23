# Exact adaptive one-lie local tournament comparison budgets through 42 vertices

Cycle 137/223 · 000122 (manifest only; independent finite graph parity). Previous pass gave exact fixed budgets r4/r5. Here adaptive comparisons attain the information Hamming bound at EVERY tested r=4,...,42, with explicit deterministic decision trees and no repeated physical comparisons.

Let d=binom(r,2) binary arc signs modulo common reversal, and allowed queries compare two incident arcs (edges of L(K_r)). At most one queried bit can be wrong; no repeated pair. Let b(d) be least b with 2^b≥d+b. The optimum adaptive worst-case cost for every r=4,...,42 is exactly
  d−1+b(d).
Examples r4:9 (same fixed9); r5:13 (fixed15); r6:19; r7:25; r8:33; r9:41; r10:50; r19:178; r20:197; r42:870. The all-r extension of this finite exact certificate is not claimed proved.

## Lower bound
There are 2^(d−1) possible assignments up to reversal. Pad any successful variable-length strategy to q fresh queries (available in this range) without changing its final decision. For a fixed assignment, the no-lie transcript and first-lie-at-each-of-q transcripts are distinct: their first divergence from the clean response occurs at the selected position, with later path choices determined by earlier answers. Different assignments have disjoint sets of such transcripts. Therefore 2^(d−1)(q+1)≤2^q. Writing q=d−1+b gives exactly 2^b≥d+b. This counts actual binary transcripts, not real-number probes.

## Construction as an interval fault-location problem
Read d−1 comparisons along the following Hamilton PATH of L(K_r): list arcs grouped by their smaller endpoint i=0,..,r−2, increasing larger endpoint in even i groups and decreasing in odd groups. Consecutive groups share their boundary larger endpoint or next smaller endpoint. All these tree queries are distinct. Tree answers give provisional arc signs. Either there is no tree error (one lie may still occur), or one of d−1 tree edges is wrong (lie already spent). Correcting that edge toggles exactly its associated suffix of provisional labels. For a fresh comparison between path positions a<b, XOR its physical answer with the provisional answer. Its true normalized bit is 1 precisely when the original tree error lies in [a,b); if no original error, true bit=0. The only remaining possible lie is on the no-original-error branch.

Thus state consists of a set P of spent-lie candidates (tree-edge error positions or the no-error symbol), and flag u that the no-error candidate still has its possible future lie. Query interval I. Answer0 retains P\I and u; answer1 retains P∩I plus the no-error symbol if u=1, and clears u. Stop once possible original error is unique, regardless of remaining lie flag. If R queries remain, the binary transcript lower bound at this state is |P|+u(R+1); prune states exceeding 2^R. This is valid even if a leaf stops early, by abstract padding. Each comparison removed from the bank once used along a branch.

## Exact reproducible finite certificate
The following is the complete search recurrence, ordering feasible tests by balance of their two remaining transcript weights. Every r=4..42 succeeds at exactly the information lower bound. This was executed using exact integer bitsets in JS, with 12,652 normalized fault scenario checks (each possible faulty tree edge plus no tree error and each possible later lie position), zero failures; all query pairs were incident and distinct along every path. The tree is the constructive certificate; the bound is not a heuristic extrapolation. Python replay:

```python
from functools import lru_cache
def certificate(r):
    E=[]; path=[]
    for i in range(r-1):
        group=[]
        for j in range(i+1,r):
            group.append(len(E)); E.append((i,j))
        path.extend(group if i%2==0 else group[::-1])
    d=len(E); pos={v:i for i,v in enumerate(path)}
    edges=[]
    for i in range(d):
        for j in range(i+1,d):
            a,b=sorted((pos[i],pos[j]))
            if b-a!=1 and set(E[i])&set(E[j]):
                edges.append((i,j,a,b,((1<<b)-1)^((1<<a)-1)))
    R=0
    while 2**R<d+R: R+=1
    none=1<<(d-1)
    @lru_cache(None)
    def solve(P,u,used,R):
        p=P.bit_count()
        if p+u<=1: return ('leaf',P|u*none)
        if R==0 or p+u*(R+1)>2**R: return None
        pref=[0]
        for i in range(d-1): pref.append(pref[-1]+((P>>i)&1))
        choices=[]
        for k,(i,j,a,b,I) in enumerate(edges):
            c=pref[b]-pref[a]; w0=p-c+u*R; w1=c+u
            if 0<w0<=2**(R-1) and 0<w1<=2**(R-1) and k not in used:
                choices.append((abs(w0-w1),k))
        for _,k in sorted(choices):
            i,j,a,b,I=edges[k]; U=used+(k,)
            L=solve(P&~I,u,U,R-1)
            if L is None: continue
            H=solve((P&I)|(none if u else 0),0,U,R-1)
            if H is not None: return ((i,j),L,H)
        return None
    tree=solve(none-1,1,(),R)
    assert tree is not None
    for fault in range(-1,d-1):
        for lie in (range(-1,R) if fault<0 else [-1]):
            T=tree; depth=0; used=set()
            while T[0]!='leaf':
                i,j=T[0]; a,b=sorted((pos[i],pos[j]))
                assert b-a!=1 and set(E[i])&set(E[j])
                assert (i,j) not in used
                used.add((i,j))
                bit=int(a<=fault<b)^int(lie==depth)
                T=T[1+bit]; depth+=1
            assert T[1]==(none if fault<0 else 1<<fault)
            assert depth<=R
    return d-1+R
for r in range(4,43): print(r,certificate(r))
```

For size5 the extra budget is four queries, compatible with all 9 tree-error positions and five distinct no-tree-error transcripts (including a late lie), 14 possible normalized scenarios. For size42 the tree has 860 queries and ten additional decisions; 871 normalized scenarios verified. This is exact because normalization removes every dependency on the unknown true arc assignment. The adaptive search is tiny: size42 used 1739 recursive calls (essentially a full binary tree). Structural interval geometry looks promising for general r, but finite certificates alone do not prove every r.

Roots: [one-lie Hamming bound even-pool slab windows](https://github.com/eliottcassidy2000/math/commit/e81d29d6dff16357eb99522a5c0189b59c27e730), [two adaptive announced erasures](https://github.com/eliottcassidy2000/math/commit/c92d7363b1479d27986d5069ad86e79b0e2222c5), [hidden Fano parity secant interval fault frontier](https://github.com/eliottcassidy2000/math/commit/aa9bb465cf6d3cc246aa0cd4c1328152f41bfb24). The construction retains exactly the first erroneous boundary, making an explicit bridge to the Gilbreath first-hit mark and 1/8 wedge repair, without pretending that the prime conjecture follows.
