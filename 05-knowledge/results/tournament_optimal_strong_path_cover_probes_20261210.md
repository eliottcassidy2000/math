# Optimal strong-tournament probes for the entire ordered path-cover profile

2026-12-10 · gauss. **Proved.** Given any tournament \(B\), a short list of *ordinary Hamiltonian path counts in strong tournaments* recovers every ordered path-cover count of \(B\). Each probe inserts \(B\) as one homogeneous block. Recovering the \(r\)-path entry takes only \(2r-2\) singleton slots, and no homogeneous-block probe with fewer new vertices can see that entry. This complements the [two-read multiplicative construction](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/tournament_three_singleton_closure_two_multiplicative_path_reads_20261210.md).

Write \(L_r(B)\) for the number of ordered \(r\)-tuples of nonempty disjoint directed paths covering \(B\); in particular \(L_1=H(B)\). If a spanning path in the substituted tournament visits the block in \(r\) runs, the \(r-1\) internal gaps each contain at least two outside vertices. One singleton cannot both receive an arc from the block and send an arc into it. Hence with \(2k\) exterior vertices, the count is a linear combination only of \(L_1,\ldots,L_{k+1}\): contract its block runs to repeated symbols, count the allowable exterior patterns, then fill the runs with an ordered cover of \(B\). This elementary reduction works with arbitrary outside arcs.

## The optimal alternating shell

For a positive integer \(k\), put exterior vertices \(1,\ldots,2k\) in increasing transitive order, let \(B\) beat each odd vertex, and let each even vertex beat \(B\). The quotient has the directed cycle \(B,1,2,\ldots,2k,B\); its blow-up by \(B\) is strong, regardless of \(B\)'s internal arcs. Write \(H_k(B)\) for its path count. There are fixed nonnegative integer coefficients with
\[
 H_k(B)=\sum_{r=1}^{k+1} a_{k,r}L_r(B),\qquad a_{k,k+1}=k!.
\]
Indeed at maximum runs, all \(2k\) exterior vertices lie in two-vertex internal gaps, of type odd-to-even. The only perfect matching into valid odd-to-even pairs is \((1,2),(3,4),\ldots,(2k-1,2k)\): the first even forces the first odd, and induction then forces the rest. The gap pairs can be arranged in any order, giving \(k!\).

This also **minimizes the positive final coefficient** for this vertex budget, even if the external tournament is arbitrary. Any maximum-run pattern with exactly \(2k\) outside vertices comes from a perfect matching from block-out neighbors to block-in neighbors in the graph of allowed exterior arcs. Each perfect matching gives exactly \(k!\) distinct patterns. Thus the coefficient is \(k!\) times that matching count, or zero. The alternating shell simultaneously attains the least vertex count and least nonzero leading coefficient.

For lower coefficients, place the exterior labels in \(r+1\) ordered buckets, one for each gap including the two ends. Every bucket has its forced increasing order. The first bucket can be empty or end even, the last can be empty or start odd, and each internal bucket starts odd and ends even. This is an exact finite coefficient algorithm with no reference to \(B\). Process labels in increasing order and keep for each bucket only emptiness and parity of its last label, enforcing its first label at time of insertion.

## Recovery using strong probes only

The \(k=1\) alternating shell gives \(H_1=3L_1+L_2\). The [three-singleton cyclic closure](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/tournament_three_singleton_closure_two_multiplicative_path_reads_20261210.md) gives \(J=5L_1+2L_2\). Thus \(L_1=2H_1-J\), then \(L_2=H_1-3L_1\). For \(k\ge2\), subtract the already decoded terms and divide by \(k!\) to read \(L_{k+1}\). For \(B\) on \(n\ge2\) vertices this uses \(n\) strong probes and at most \(\max(n+3,3n-2)\) vertices in any of them. The \(n=1\) profile is trivial. Integer division is important: the bare readouts modulo a prime dividing \(k!\) do not by this step recover the last coefficient.

Consequently the full ordered path-cover profile is **exactly what every homogeneous closure can see**: equal profiles give equal Hamiltonian counts in any common exterior tournament, and equality for the probes here forces equal profiles. This is not the stronger assertion that path-cover profiles control nonhomogeneous single-vertex insertions or solve Chan–Pak.

## Exact replay

```python
from collections import Counter
from itertools import combinations, permutations

def coeff(k,r):
    tab = Counter({(0,)*(r+1):1})
    for j in range(1,2*k+1):
        odd = j%2
        new = Counter()
        for state, mass in tab.items():
            for b in range(r+1):
                if state[b] or b==0 or odd:
                    ss=list(state); ss[b]=1 if odd else 2
                    new[tuple(ss)]+=mass
        tab = new
    return sum(m for x,m in tab.items()
               if x[0]!=1 and all(z==2 for z in x[1:r]))

def hp(g):
    n=len(g); dp=[[0]*n for _ in range(1<<n)]
    for i in range(n): dp[1<<i][i]=1
    for s,row in enumerate(dp):
        for j,v in enumerate(row):
            if v:
                for h in range(n):
                    if not s>>h&1 and g[j][h]:
                        dp[s|1<<h][h]+=v
    return sum(dp[-1])

def profile(g):
    n=len(g); out=[0]*(n+1)
    for p in permutations(range(n)):
        bad=sum(not g[a][b] for a,b in zip(p,p[1:]))
        for cuts in range(bad,n):
            out[cuts+1]+=sum(1 for _ in combinations(range(n-1-bad),cuts-bad))
    return out

def shell(g,k):
    n=len(g); N=n+2*k
    return [[(g[i][j] if i<n and j<n else i<j if i>=n and j>=n
              else (j-n)%2==0 if i<n else (i-n)%2==1)
             for j in range(N)] for i in range(N)]

from math import factorial
for k in range(1,5):
    assert coeff(k,k+1)==factorial(k)
for n in range(1,5):
    pairs=list(combinations(range(n),2))
    for mask in range(1<<len(pairs)):
        g=[[False]*n for _ in range(n)]
        for j,(u,v) in enumerate(pairs):
            g[u][v]=bool(mask>>j&1); g[v][u]=not g[u][v]
        L=profile(g)
        for k in (1,2):
            assert hp(shell(g,k))==sum(coeff(k,r)*L[r]
                                      for r in range(1,min(n,k+1)+1))
```
