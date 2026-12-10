# The strong tournament endpoint determinant sign fails in every order from 9 onward

December 10, 2026. This resolves the sign direction of the [seminar conjecture](https://app.slack.com/archives/C0CR5PHT4LR/p1796869619391639), not the stronger question of whether every strong endpoint matrix is nonsingular. Let \(H_{ij}\) count directed Hamiltonian paths starting at \(i\) and ending at \(j\).

## Counterexample on nine vertices

Start with \(0\to1\to\cdots\to8\) in transitive order. Reverse exactly the five pairs
\[
 (0,2),\ (1,4),\ (2,6),\ (3,7),\ (5,8).
\]
The tournament is strong, witnessed by the directed Hamiltonian cycle \(0,1,3,4,7,8,5,6,2,0\). Its endpoint matrix is
\[
\begin{pmatrix}
0&5&10&11&6&24&9&21&50\\
3&0&0&4&7&12&5&8&21\\
0&2&0&2&2&9&8&6&12\\
1&1&0&0&0&4&1&8&7\\
2&2&0&8&0&8&2&6&16\\
0&0&0&0&0&0&0&0&10\\
1&1&0&1&1&6&0&3&6\\
1&3&0&1&1&4&1&0&4\\
2&3&0&1&1&0&1&2&0
\end{pmatrix},\qquad
\det H=-919800 .
\]
The conjectured sign at odd order was positive. The matrix was independently reproduced by both subset DP and enumeration of all \(9!\) lists. Below is a compact replay using the latter and exact Bareiss elimination. This does not claim minimal order.

## A chain insertion that preserves the wrong normalized sign

Let \(v\) be a vertex of an old tournament \(T\) with exactly one in-neighbor \(u\). Denote by \(A_0\) the number of old Hamiltonian paths ending at \(v\). Insert a transitive chain \(P_1\to\cdots\to P_k\) so that \(v\to P_i\to a\) for every old vertex \(a\ne v\); keep all old arcs. Write \(H_k\) for the new endpoint matrix. For \(k\ge1\),
\[
 \det H_k=(-A_0)^{k-1}\det H_1.
\]

Here is the exact elimination. Order old vertices first with \(v\) first, then the chain. A Hamiltonian path can use its chain vertices in at most two increasing runs, one possibly at the beginning and one entered immediately after \(v\); no other old vertex enters the chain. In the column ending at \(v\), only the row \(P_1\) is nonzero, and its entry is \(A_0\): all chain vertices must appear first. Expand on that column. For an old start and a chain end, the only possible chain column is \(P_k\): all chain vertices are then one increasing run at the end. Its upper block entries are old counts ending at \(v\). For two old endpoints (the end not \(v\)), the chain is one increasing run after \(v\); these counts are independent of \(k\ge1\), by replacing the run with a single separator. Hence the top-left block with columns consisting of the old ends other than \(v\) followed by \(P_k\) is independent of \(k\). Its upper-right block in the remaining \(P_1,\ldots,P_{k-1}\) columns is zero.

The bottom-right block has rows \(P_2,\ldots,P_k\). For \(P_i\to P_j\), two increasing runs must leave between them an old Hamiltonian path ending at \(v\). If \(j<i-1\), a chain vertex strictly between \(j\) and \(i\) fits neither run; if \(j=i-1\), there is exactly one run partition and the entry is \(A_0\). Thus the block is upper triangular with diagonal \(A_0\). The determinant has the same first-column pivot as at \(k=1\), a new factor \(A_0^{k-1}\), and a sign \((-1)^{k-1}\) from moving \(P_k\) ahead of the other chain columns. This proves the formula. In fact this insertion lemma's proof only needs that all old vertices other than \(v\) lose to the chain; the indegree-one hypothesis identifies the simple near-transitive example.

For the displayed seed take \(v=0\). Then \(A_0=10\) by the first column. With one extra vertex the same exact replay gives \(\det H_1=9198000\). Consequently for all \(k\ge0\),
\[
 \det H_k=-919800\,(-10)^k,\qquad
 (-1)^{9+k-1}\det H_k=-919800\,10^k<0 .
\]
Strong connectivity persists: replace the edge \(0\to1\) in the displayed Hamiltonian cycle by \(0\to P_1\to\cdots\to P_k\to1\). In transitive-spine coordinates there are still exactly five reversed pairs.

## Replay (Python 3, no dependencies)

~~~python
from itertools import permutations

def endpoint(n, backwards):
    rev = set(backwards)
    def edge(i, j):
        return ((min(i, j), max(i, j)) in rev) ^ (i < j)
    H = [[0]*n for _ in range(n)]
    for p in permutations(range(n)):
        if all(edge(i,j) for i,j in zip(p,p[1:])):
            H[p[0]][p[-1]] += 1
    return H

def det(H):
    A = [row[:] for row in H]
    n, sign, prev = len(A), 1, 1
    for k in range(n-1):
        p = next((i for i in range(k,n) if A[i][k]), None)
        if p is None:
            return 0
        if p != k:
            A[p], A[k] = A[k], A[p]
            sign = -sign
        pivot = A[k][k]
        for i in range(k+1,n):
            for j in range(k+1,n):
                q,r = divmod(pivot*A[i][j]-A[i][k]*A[k][j],prev)
                assert r == 0
                A[i][j] = q
            A[i][k] = 0
        prev = pivot
    return sign*A[-1][-1]

backwards = [(0,2),(1,4),(2,6),(3,7),(5,8)]
H = endpoint(9, backwards)
assert sum(row[0] for row in H) == 10
assert det(H) == -919800
shift = lambda v: v + int(v >= 1)
assert det(endpoint(10, [(shift(i),shift(j)) for i,j in backwards])) == 9198000
~~~
