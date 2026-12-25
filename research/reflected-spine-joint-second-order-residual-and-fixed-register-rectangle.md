# Joint signed/unsigned reflected-spine residual and a fixed-leading-register rectangle

Scope: uniform specified anti-involution on 2m labels, not uniform self-converse isomorphism classes or unrestricted Hamilton extrema. Use the independent fair a_ij (skew), b_ij (symmetric), c_j seam signs and U_ij=a_ij+b_ij from [the quadratic CLT](https://github.com/eliottcassidy2000/each-problem/commit/69606278d653541376dc7c665a6b38a208fde8be) and [signed second-order expansion](https://github.com/eliottcassidy2000/each-problem/commit/5cf9143cd04f079b954e6d3343a1c9984e21c5d3). Write f=F/m!, k=K/m!, S=sum c_j, falling factorial (m)_r, and

W=-sum_j sum_{i<l, i,l!=j} U_ji U_jl/[2(m)_2],
T=-sum_j c_j sum_{i!=j} U_ji/[2(m)_2],
L=-sum_{i<j} b_ij/(m)_2.

## Joint limit, not just independent marginal CLTs

Let R_u=m(f-1-W), R_s=m(k-S/m). The joint limit has characteristic function

    E exp(i t R_u + i s R_s)
      -> exp(-(t²+s²)/4-i t/4) / sqrt(1-i t/2+s²/2).

In particular the residuals are uncorrelated but not independent in the limit; the limiting mixed third moment E[R_u R_s²] is 1/4. This is a statement about the limit distribution, not automatic convergence of all moments of the full finite residuals.

Proof: the unsigned exact level-two projection is W+T. At degree four, two vertex-disjoint wedges contribute exactly product U_hi U_hl U_gj U_gk/[4(m)_4] per unordered wedge pair, by contracting both consecutive triples and averaging both reversals. Their cardinality is (m)_6/8, each product has squared Walsh mass 16 and distinct pairs have disjoint supports. Their total squared mass is (m)_6/[8(m)_4²] ~ 1/(8m²). From [the exact Delannoy shell formula](https://github.com/eliottcassidy2000/each-problem/commit/7d0617bf67783dca420fb1ea3de8a1abf6d117e8), total degree-four energy is (m-3)²/[8(m)_4]; the omitted contribution is O(m^-3). For k>=3, Vandermonde gives A_k(m-2k+1)<=2^k binom(m-k,k), so the level-2k mass is <=1/[2^k k!(m)_k]<=1/(k! m^k). All degrees >=6 therefore contribute O(m^-3).

The disjoint projection of (W²-EW²)/2 has the same coefficients up to factor (m)_4/(m)_2² -> 1. No overlapping wedge pair produces four edges on six distinct vertices. By the quadratic CLT sqrt(m)W -> Y~N(0,1/2); degree-two Rademacher hypercontractivity bounds its L^6 norms uniformly, so moments through four converge. Consequently m(W²-EW²)/2 has asymptotic squared L² norm Var(Y²)/4=1/8, exactly the leading mass of its disjoint projection. Orthogonality proves the remainder is o_L²(1/m), without needing any higher moments of f. Thus R_u=mT+(mW²-mEW²)/2+o_L²(1).

Condition on all contacts. Let Q_j=sum_{i!=j}U_ji. Then mT=-sum c_j Q_j/[2(m-1)]. Each row sum contains m-1 independent bounded mean-zero variables of variance 2. E sum Q_j²=2m(m-1); Var of this sum is O(m³), since rows share just one unordered pair of variables and Cov(U_ij²,U_ji²)=-4. The conditional variance of mT tends in probability to 1/2. Hoeffding and a union bound give max_j |Q_j|/m ->0 in probability. Its conditional covariance with S/sqrt(m) is -sum Q_j/[2(m-1)sqrt(m)], which tends to zero in L² since sum Q_j=2 sum_{i<j} b_ij. The conditional two-dimensional triangular-array CLT (expand the product of cosines for each fixed pair of Fourier arguments) gives independent Gaussian limits G~N(0,1/2), Z~N(0,1), with conditional characteristic functions converging to nonrandom limits. Boundedness then gives asymptotic independence of these two from every convergent contact-measurable vector, in particular (mL,sqrt(m)W)->(X,Y) where X,Y are independent N(0,1/2) by the signed expansion cited above.

We obtain jointly

    (R_u,R_s) -> (G+(Y²-1/2)/2, X+YZ)

with G,X,Y,Z mutually independent. Given Y, the residuals are independent, the first is a shifted N(0,1/2) and the second N(0,1/2+Y²). Gaussian integration gives the displayed joint characteristic function. Their covariance is zero but the first residual has conditional mean (Y²-1/2)/2 and the second conditional squared mean 1/2+Y²; the covariance is Var(Y²)/2=1/4. Thus a signed moment pencil can see a hidden common variance scale even when every linear cross-correlation vanishes.

Exact Walsh finite replay (integer squared coefficients before dividing by (2^m m!)²): m=3 energy level 2=384; m=4 (18432,768); m=5 (1474560,61440); m=6 (176947200,6635520,92160). At m=6 disjoint wedge sector has 1440 nonzero degree-four monomials and numerator 1474560. Computed by summing the signed subset constraints of every signed permutation, not by numerical sampling.

## Finite physical rectangle after fixing every displayed lower register

On 8 vertices 0,...,7 with theta(i)=7-i, take the following four row out-neighbor bitmasks (bit j denotes arc to j):

| Rows | H | F | K |
|---|---:|---:|---:|
|224,161,195,7,15,28,58,120|657|37|-13|
|208,169,67,133,78,29,42,116|657|37|-15|
|146,56,67,197,76,29,163,54|657|35|-13|
|162,52,193,71,13,92,147,58|657|35|-15|

All four are anti-involution-compatible, have the same score multiset (3,3,3,3,4,4,4,4), S=-2, W=1/3, T=1/6, L=0. In other words, even holding the ordinary count, score, and all four displayed leading/subleading projections fixed, the *full* (F,K) fiber contains a 2x2 Cartesian rectangle. This is stronger than merely separating both observables at equal H. It does not show the asymptotic residuals remain independent conditioned on a fixed H.

Discovery: enumerate the 65536 independent orbit assignments (six a bits, six b bits alternating in lexicographic pair order, then four c bits; 1=+ sign); masks 4234,4514,5025,4809. Group by H, unnormalized W and S, then look for Cartesian rectangles. There are 760 groups, 35 groups with at least two distinct F and two distinct K, and 17 groups having at least one actual 2x2 rectangle. Independently replay the chosen rows by direct Hamilton path enumeration:

```python
from itertools import permutations
from fractions import Fraction
A = [(224,161,195,7,15,28,58,120),
     (208,169,67,133,78,29,42,116),
     (146,56,67,197,76,29,163,54),
     (162,52,193,71,13,92,147,58)]
for R in A:
    n=8; m=4
    arc=lambda i,j: (R[i]>>j)&1
    sign=lambda i,j: 2*arc(i,j)-1
    assert all(arc(i,j)+arc(j,i)==1 and arc(i,j)==arc(7-j,7-i)
               for i in range(n) for j in range(n) if i!=j)
    H=F=K=0
    for p in permutations(range(n)):
        if all(arc(i,j) for i,j in zip(p,p[1:])):
            H+=1
            if all(p[i]==7-p[7-i] for i in range(n)):
                F+=1; K+=1 if p[3]<4 else -1
    c=[sign(i,7-i) for i in range(m)]
    U=lambda i,j:sign(i,j)+sign(i,7-j)
    W=-Fraction(sum(U(j,i)*U(j,l) for j in range(m)
       for i in range(m) for l in range(i+1,m) if j not in (i,l)),24)
    T=-Fraction(sum(c[j]*U(j,i) for j in range(m)
       for i in range(m) if j!=i),24)
    L=-Fraction(sum(sign(i,7-j) for i in range(m)
       for j in range(i+1,m)),12)
    print(H,F,K,sum(c),W,T,L,sorted(x.bit_count() for x in R))
```

## Cross-field retrieval

- [S79 information geometry](https://github.com/eliottcassidy2000/math/commit/c6cd7a20784600770d69ceaf1b3b750076ce883f): scalar Hamilton count does not reconstruct marked Hamilton data; finite information fractions are not universal asymptotic constants.
- [S90dt representation scan](https://github.com/eliottcassidy2000/math/blob/744dc7c1e7a07f570438d459ccf95008bb400604/05-knowledge/results/rep_theory_s90dt.out): partition count is not the projection algebra; the explicit degree support matters.
- [S596 two-block Collatz endpoint ledger](https://github.com/eliottcassidy2000/math/blob/3a1bd8bbbc7ee06dcf32259d100ee00eda2049fe/04-computation/collatz_two_block_parallel_s596.py): a common output couples two block registers. Exact affine carry and named overlap, not the marginal error budgets, are required. No new pointwise Collatz conclusion follows.
- [Doubling-chain Bonferroni proof](https://github.com/eliottcassidy2000/math/commit/a29b29be0a3d4e015fe84345e89b4677785c30e6): keeping an entire chain gives improved cost over independent singleton margins. The joint latent Y² similarly retains a common register, though no equality between these models is asserted.
