# Overlapping labeled writhe panels: positive cross shift despite two negative variance shifts

This complements [one-panel radial Hamilton size-bias](https://github.com/eliottcassidy2000/each-problem/commit/73d445bc7f39f0f644fd6236782aded57c5c10c8) and [joint reflected residuals](https://github.com/eliottcassidy2000/math/commit/b32f8587de2206b0666ba3a30b2482c8b84a46a3). This is about ordinary uniform labeled tournaments, not a specified anti-involution, and establishes an exact degree-two moment projection, not a full conditional density expansion.

On n=3r labels in consecutive blocks A,B,C of size r, write x_ij=+1 if the arc goes from i<j to j, and -1 otherwise; these are independent fair bits. Let P be the sum of x on the induced panel A∪B and Q the corresponding sum on B∪C, with m=binom(2r,2). Use h=H/EH as the Hamilton size-bias likelihood. Under the uniform law, E(P,Q)=0 and Cov(P,Q)=binom(r,2). Write Z=(P,Q)/sqrt(m).

The exact change of the second moments under size bias is

    E[(h-1)P²] = E[(h-1)Q²] = -2(2r)(2r-1)(2r-2)/(3n(n-1)),
    E[(h-1)PQ] = +2r(2r²+3r-2)/(3n(n-1)).

Thus as r→∞, the covariance of the unweighted Z tends to Σ=[[1,1/4],[1/4,1]], while

    n E[(h-1) ZZᵀ] -> Δ = [[-8/9,2/9],[2/9,-8/9]].

Both panel variances decrease, yet their cross second moment increases. No independent additive combination of the two centered squares can produce this sign pattern.

## Proof: marked outward stars

The degree-two Walsh projection of h is W=-2/(n)_2 sum_v sum_{i<j,i,j!=v} y_vi y_vj, with y_vi=x_vi for v<i and y_vi=-x_iv for v>i. Indeed in the random planted Hamilton path, two selected edges must be adjacent (disjoint edges cancel under independent reversal of their contiguous two-site blocks). A prescribed consecutive triple or its reversal has probability 2/(n)_2; its two factors have opposite signs in outward-star orientation. Thus only these pairs survive. Since P²,Q²,PQ are degree two, orthogonality makes the following identities exact without any remainder estimate.

For any edge panel G put s_G(v)=sum_{v--i in G} sign(i-v). The signed unordered wedge mass within G is (sum_v s_G(v)^2-2|G|)/2. For different panels G,H, the ordered bilinear mass is sum_v s_G(v)s_H(v)-2|G∩H| (subtract each shared edge counted at both ends). Multiplying these by the preceding coefficient, including a factor of two for a square, gives the formulas for arbitrary physical panels.

In a contiguous induced p-label panel, s(v)=p-1-2j for local index j, hence the within-panel mass is p(p-1)(p-2)/6. For our two panels only shared vertices v∈B contribute to the bilinear star mass. At local position j in B the two signs sum to -1-2j and 2r-1-2j. Their product sum over j=0,...,r-1 is -r(2r²+1)/3. Subtract 2|G∩H|=r(r-1); the bilinear wedge total is -r(2r²+3r-2)/3. This proves the claimed exact formulas.

## Limiting quadratic pencil

The ordinary CLT on the three disjoint arc groups (overlap, P-only, Q-only) gives Z -> N(0,Σ), and moments through degree four converge (uniform fourth and higher bounds for independent Rademacher sums). The orthogonal quadratic projection of n times the panel-conditioned likelihood h-1, onto the finite-dimensional span of Z_1²-1, Z_2²-1, Z_1 Z_2-E(Z_1 Z_2), therefore has coefficients converging to those of

    Zᵀ A Z - tr(A Σ),   A=(1/2)Σ^-1 Δ Σ^-1.

In the symmetric/antisymmetric basis A has eigenvalues -16/75 and -80/81. In original coordinates,

    A=[[-1216/2025,784/2025],[784/2025,-1216/2025]].

In particular the polynomial mixed coefficient is 1568/2025, strictly nonzero. This is a concrete two-panel coupling beyond a sum of the separate radial centered squares. It does not assert convergence of the full conditional likelihood in L²; the finite-dimensional projection converges because its Gram matrix and three response moments converge, the limiting Gram matrix is invertible, and no unobserved higher-degree terms enter these moments.

## Exact finite verification

At r=2 (all 32768 labeled six-site tournaments), an independent subset/last-vertex Hamilton DP gives sum H=737280, sum HP²=sum HQ²=4030464, and sum HPQ=1130496. Dividing by sum H gives variance shift -8/15 and cross shift +8/15, respectively. The vertex count and exact sums are reproducible with a simple bitmask DP:

```python
from itertools import combinations
n=6; edges=list(combinations(range(n),2)); N=1<<n
out=[0,0,0,0]
for mask in range(1<<len(edges)):
    adj=[0]*n; P=Q=0
    for k,(i,j) in enumerate(edges):
        s=1 if mask>>k&1 else -1
        if s==1: adj[i]|=1<<j
        else: adj[j]|=1<<i
        if j<4: P+=s
        if i>=2: Q+=s
    dp=[[0]*n for _ in range(N)]
    for i in range(n):dp[1<<i][i]=1
    for S in range(1,N):
        for i in range(n):
            if not dp[S][i]:continue
            for j in range(n):
                if not S>>j&1 and adj[i]>>j&1:dp[S|1<<j][j]+=dp[S][i]
    h=sum(dp[-1])
    for k,v in enumerate((h,h*P*P,h*Q*Q,h*P*Q)):out[k]+=v
assert out==[737280,4030464,4030464,1130496]
```

Cross topic: [S86 Todd ascent coding](https://github.com/eliottcassidy2000/math/blob/8b5c48531c03ffb5cddbfeb5f2216c5062754993/04-computation/todd_class_tournament_cgf.py) keeps the ascent statistic; [star-code moment blindness](https://github.com/eliottcassidy2000/math/blob/8b5c48531c03ffb5cddbfeb5f2216c5062754993/research/ramanujan-tournament-star-code-sharp-Hamilton-moment-blindness.md) retains the named local constraints; [S596 Collatz endpoint ledger](https://github.com/eliottcassidy2000/math/blob/3a1bd8bbbc7ee06dcf32259d100ee00eda2049fe/04-computation/collatz_two_block_parallel_s596.py) is an unrelated common-register example. Here cross stars on the overlapping vertices have the opposite sign to within-panel stars. No general Hamilton extremal or Collatz conclusion.
