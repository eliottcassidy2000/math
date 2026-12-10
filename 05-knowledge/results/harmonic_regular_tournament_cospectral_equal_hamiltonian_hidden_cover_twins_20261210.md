# Two regular tournaments agree on every adjacency power and on Hamiltonian paths, but split after gluing

The archive's [June spectral separator](https://github.com/eliottcassidy2000/math/commit/28036b5a381a46d33ffa1e0b06d51a5b06d3dff2) found cospectral tournaments with different Hamiltonian counts. The [new cubic cover coordinate](https://github.com/eliottcassidy2000/math/commit/e9f9dd54192ac42c38262e279fede20b32bfeae6) lets us ask a strictly more discriminating question: can regular tournaments agree on the full adjacency spectrum **and** their Hamiltonian count, yet disagree after the same strong gluing? Yes. Two regular eleven-vertex boards have that property. Their exact difference in ordered path-slot profiles is 2(m³-m).

Their row masks (bit j records i -> j) are:
```
A: 1562,684,913,1620,962,157,295,1353,1067,1504,118
B: 692,301,1368,465,866,1228,1667,790,1633,1070,155
```
Every row has five outgoing arcs, and the diagonal and antisymmetry can be checked directly. Both adjacency characteristic polynomials, listed by descending coefficient, are
```
1,0,0,-55,-176,-572,-1067,-1694,-1800,-1391,-646,-120
```
Both Hamiltonian counts are 92973. Their unordered two-path cover counts are respectively 787623 and 787629. The values of F_A(m) and F_B(m) for m=1,2,3 are
```
A: 92973, 1761192, 17214303
B: 92973, 1761204, 17214351
```
At regular order eleven, the universal top-three-coefficient law says the difference is odd of degree at most five. These three evaluations determine it exactly as F_B-F_A=2(m³-m). So the full spectral agreement has not hidden a new degree-five mode here; it has hidden precisely the same cubic gluing direction seen at order nine.

## Closing them preserves their shared spectrum

A uniform attachment treats every vertex of the original block identically from each new outside vertex. For a regular block, the vector of all ones spans an invariant line, and its sum-zero complement is invariant under adjacency. Inside the uniformly attached board, that complement receives no outside coupling and contributes exactly the original adjacency polynomial with its regular eigenvalue factor removed. The remaining space (the constant line together with all satellite coordinates) has the same matrix for both boards. Consequently **every identical uniform attachment is still cospectral**, including any number of successive [strong directed-triangle closures](https://github.com/eliottcassidy2000/math/commit/0d698da864580c0b952412f3a69e8a4eae144138), which can all be viewed as one uniform extension of the original block.

After one triangle closure the Hamiltonian count is F_2+H, so the two now-strong thirteen-vertex tournaments have respectively 1,854,165 and 1,854,177 paths, still with identical spectra. At every subsequent closure the difference stays positive: the initial difference is twice the single central-factorial basis polynomial p_1=m³-m, and the tridiagonal triangle operator in that basis is nonnegative with a nonzero down step from p_1 to p_0 and a positive stay at p_0. Thus this supplies an infinite sequence of strong cospectral pairs, descended from bases whose Hamiltonian count was itself identical.

## Exact replay

Compute endpoint DP for each induced subset and convolve across the disjoint path slots. For the adjacency characteristic polynomial use the following integer recurrence, which also makes the test independent of floating-point eigenvalues.
```python
from itertools import product

def replay(rows):
    n=len(rows)
    A=[[rows[i] >> j & 1 for j in range(n)] for i in range(n)]
    assert all(sum(r)==5 for r in A)
    assert all(A[i][i]==0 for i in range(n))
    assert all(A[i][j]+A[j][i]==1 for i in range(n) for j in range(i))
    Z=[[int(i==j) for j in range(n)] for i in range(n)]
    coeff=[1]
    for k in range(1,n+1):
        Z=[[sum(Z[i][l]*A[l][j] for l in range(n)) for j in range(n)]
           for i in range(n)]
        t=sum(Z[i][i] for i in range(n))
        assert t%k==0
        coeff.append(-t//k)
        for i in range(n):
            Z[i][i]+=coeff[-1]
    M=(1<<n)-1
    dp=[[0]*n for _ in range(M+1)]
    H=[0]*(M+1)
    H[0]=1
    for i in range(n):
        dp[1<<i][i]=1
    for s in range(1,M+1):
        H[s]=sum(dp[s])
        for i in range(n):
            if dp[s][i]:
                for j in range(n):
                    if A[i][j] and not (s>>j&1):
                        dp[s|1<<j][j]+=dp[s][i]
    vals=[H[M]]
    V=H
    for k in (2,3):
        W=[0]*(M+1)
        for s in range(M+1):
            t=s
            while True:
                W[s]+=H[t]*V[s^t]
                if t==0: break
                t=(t-1)&s
        vals.append(W[M])
        V=W
    return coeff,vals
```

The hidden information is a path-cover coefficient, not another adjacency trace. This construction is a Chan–Pak comparison family; it does not prove cofiniteness of Hamiltonian counts.
