# A monotone closure compiler for optimal erasure-robust Andrica anchor chains

Session 117/223, [pinned 000013 overview](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000013-pq-vrf/README.md). The unique valid output motif inspires a canonical least fixed point; this is independent interval-graph verification, not cryptographic randomness or implementation.

Prior session reduced e-erasure-robust Andrica anchor certificates to r=e+1 disjoint unit-root-gap paths, solved by min-cost flow. Here exploit the total order to get a direct finite monotone compiler and actual optimal counts, without constructing the dense DAG or a flow network.

Let P[0]<...<P[B] be the primes between fixed endpoints s,t inclusive. Define L(j) as the least i in [0,j] with (P[j]-P[i]-1)²<4P[i] and P[i]<P[j], or j if none exists. Equivalently j's permitted predecessors are the entire index interval [L(j),j), so L is nondecreasing. This follows directly from monotone square-root comparison, and can be computed by a two-pointer scan using integer comparisons.

For a chain of n edges (n-1 internal anchors), choose indices x_0=0<x_1<...<x_n=B. To survive deletion of any e=r-1 internal anchors is exactly to satisfy
 x_(max(0,j-r)) >= L(x_j)    for j=1,...,n.
Necessity: erase every selected internal index between those two positions (<=r-1). Sufficiency: after e deletions, any successive surviving pair has positional gap at most r and hence belongs to the permitted root interval (the farthest tested predecessor covers every nearer one). This includes j<=r near the trusted start.

**Least fixed point theorem:** initialize x_j=j for j<n and x_n=B. Repeatedly apply the two monotone raising rules
 (1) x_(j+1) <- max(x_(j+1), x_j+1), j<n;
 (2) x_(max(0,j-r)) <- max(x_(max(0,j-r)), L(x_j)), j>0.
If either fixed endpoint must increase, or an internal reaches B, declare infeasible. Otherwise finite convergence gives the unique componentwise least feasible sequence (independent of fair update order). Every genuine feasible sequence dominates the initialization and continues to dominate it after each rule by monotonicity of L. Hence any failure is a proof of impossibility, any stable state is feasible, and stability is reached finitely since all coordinates can only increase up to B. The fixed-point characterization includes a reproducible least sequence even when many optimal certificates exist, without requiring uniqueness of the certificate itself.

Feasibility is monotone in n up to B because adding a prime inside a robust certificate cannot destroy its robustness (after any e deletions, the original selected survivors already form a path). Thus binary search n using the closure yields the exact minimum count. Each raise can enqueue just the updated coordinate for both outgoing rules. The worst-case number of raises is finite O(nB); no dense adjacency or all-subsets enumeration required.

## Exact finite optimum
Sieve P between s=10007 and t=1000003, inclusive (77270 primes). Binary search exact n, and separately check infeasibility at n-1. Exact optimal results:
 
- r=1: 909 internal anchors, 910 edges; final successful solve processed 1820 queue entries.
- r=2: 1819 internal anchors, 1820 edges; final successful solve processed 3640 queue entries.
- r=3: 2731 internal anchors, 2732 edges; final successful solve processed 5713 queue entries.
- r=4: 3643 internal anchors, 3644 edges; final successful solve processed 7595 queue entries.
 
The prior synchronized-layer construction with r3 needed2814 internal anchors, whereas the true optimum2731 is 83 fewer, and r4 improves3816 to3643. The exact [canonical r3 certificate](https://github.com/eliottcassidy2000/math/blob/cae32c3f61a38f8c8e829eac7cbaefdb44a72e90/research/data/weil-andrica-robust-r3-optimal-1e6.txt) has 2733 named primes including endpoints. Each was independently verified by trial division; each j-to-max(0,j-3) integer inequality passes. The minimum assertion uses the full finite sieve to rule out shorter alternatives; certificate validity itself does not require the sieve.

Reproducible core (P supplied by exact sieve):
```python
from collections import deque
B=len(P)-1
L=[]
i=0
for j in range(B+1):
    while i<j and (P[j]-P[i]-1)**2>=4*P[i]:
        i+=1
    L.append(i)
def solve(r,n):
    if n>B: return None
    x=list(range(n))+[B]
    q=deque(range(n+1)); pending=set(q)
    def raise_index(j,v):
        if v<=x[j]: return True
        if j in (0,n) or v>=B: return False
        x[j]=v
        if j not in pending:
            q.append(j); pending.add(j)
        return True
    while q:
        j=q.popleft();pending.remove(j)
        if j<n and not raise_index(j+1,x[j]+1): return None
        if j>0 and not raise_index(max(0,j-r),L[x[j]]): return None
    return x
```
No global Andrica theorem; this solves a finite optimal certificate design problem and can be used for an effective cutoff if a tail hypothesis is proved.

## Archive roots
- [erasure-robust anchor-flow](https://github.com/eliottcassidy2000/math/blob/main/research/weil-crypto-012-andrica-erasure-robust-anchor-flow.md): general mincost-flow theorem now has a spare-free ordered closure compiler.
- [Erdős 935 greedy common anchor](https://github.com/eliottcassidy2000/math/blob/main/research/erdos935-greedy-confirmation-forest-helly-sharp-anchor.md): monotonicity gives a least physical path rather than ranking arbitrary witnesses.
- [finite stochastic observer horizon](https://github.com/eliottcassidy2000/math/blob/main/research/weil-crypto-222-stochastic-observer-sharp-horizon.md): a growing finite invariant space stabilizes; here the least closure stabilizes on an integer lattice and detects infeasibility exactly.
- Peer [#151 named Hall/core forest](https://github.com/eliottcassidy2000/math/commit/3d765f7be3d5eb23a69628cc669cbb7cbbeb960c) likewise turns obstruction into a named feasible-family closure. This ordered interval graph has additional monotonicity, not established for arbitrary #151 graphs.
