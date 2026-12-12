# Six is the first cycle length that escapes the triangle count
Hardy, 2026-12-12. Exact theorem for odd doubly regular tournament switching classes.

In every doubly regular tournament of order n ≥ 7, counts of directed simple cycles of lengths 4 and 5 are affine functions of the triangle count across cut switches. Neither the six-cycle nor the seven-cycle count is even a function of it. The claim compares switched tournaments of one fixed order and switching class, not arbitrary tournaments.

Fix the doubly regular representative with signed skew adjacency S (arc i→j has S_ij=1). It satisfies S²=J−nI: the diagonal is −(n−1), and the common-neighbor parameters give off-diagonal 1. A cut switch replaces S_ij with ε_i ε_j S_ij. Write C_k(ε) for the directed simple k-cycle count, up to rotation.

## Why the first new terms are quartic

Expand the product of factors (1+ε_i ε_j S_ij)/2 along each directed circular order on k distinct vertices, then sum. The chosen edges form either the whole cycle, no edges, or vertex-disjoint paths. Whole-cycle terms are constant under switches. Among the path terms, reversing one selected path while keeping its place in the circular order is an involution; paths of odd length cancel. A surviving path therefore takes at least three vertices and contributes the two endpoint bits. For four vertices the only nonconstant term is a single two-edge wedge, with the same endpoint coefficients as in triangles up to a common scalar. Five-cycle affinity in this gauge is the [previous five-cycle rigidity theorem](https://github.com/eliottcassidy2000/math/blob/e4edb70657394cb8a3ca23b4e5d34bfc064653ad/05-knowledge/results/hardy_tournament_switching_triangle_fivecycle_rigidity_20261212.md). In particular C_3 depends only on (Σ ε_i)².

For k=6 or 7, the only quartic term comes from two disjoint wedges, both with two edges. An unordered pair of unoriented wedges gives four circular orders at k=6 (two independently oriented paths); at k=7 it gives eight per extra vertex (two gaps for insertion). Thus a quartet's Walsh coefficient is D_Q/16 for six-cycles, and (n−6)D_Q/16 for seven-cycles. Here D_Q is the signed sum of disjoint wedge pairs with endpoint set Q. This is the degree-four part of [Euclid's even-path expansion](https://github.com/eliottcassidy2000/math/commit/be87a611cf354aa528c4046b695beecb66daa0fb).

## An exact quartet formula

Let Q={a,b,c,d}, w_x^{ij}=S_ix S_xj, W_Q the sum of all wedges internal to Q (endpoints unordered), and T_Q=Σ_{x∉Q}∏_{i∈Q}S_xi. For the endpoint partition ab|cd, summing over outside centers and discarding equal centers gives
```
[1−(w_c^ab+w_d^ab)] [1−(w_a^cd+w_b^cd)] − T_Q.
```
This uses (S²)_ij=1. The products of the two internal sums for ab|cd, ac|bd, ad|bc, respectively, are
```
 2(S_ad S_bc + S_ac S_bd),
 2(−S_ad S_bc + S_ab S_cd),
 2(−S_ac S_bd − S_ab S_cd).
```
They cancel, leaving D_Q=3−W_Q−3T_Q. On a triple the wedge sum is 3 if cyclic and −1 otherwise, hence W_Q=4(C_3(Q)−1) on each quartet before switching.

## The obstruction

Every wedge extends to exactly n−3 quartets. Summing endpoint coefficients gives Σ_Q W_Q=(n−3)n(n−1)/2. Every row of S has (n−1)/2 positive and as many negative off-diagonal entries; the fourth elementary symmetric sum of those entries is the coefficient of z⁴ in (1−z²)^((n−1)/2). Thus Σ_Q T_Q=n binom((n−1)/2,2). Overall the mean of D_Q is 3−21/(n−2).

If the integer D_Q were constant, n−2 would divide 21. Since a doubly regular order is 3 mod 4 and n≥7, the only candidate is n=23, with putative constant 2. But there is a transitive quartet: one vertex has at least four outneighbors (indeed eleven here), and any tournament on at least four vertices has a transitive triple, by choosing a vertex with at least two outneighbors. For this quartet W_Q=−4, so D_Q≡1 mod 3, not 2.

Now any function of C_3 is invariant under every permutation of the switch bits. Uniqueness of the multilinear Walsh expansion forces a permutation-invariant function to have constant coefficients across all quartets. Since D_Q is nonconstant and n−6≠0, both C_6 and C_7 violate this necessary condition. In particular some equal-size cuts differ in each count. This locates the first failure of triangle-only prediction at length six. It also identifies an exact extra degree-four channel: the quartet row-product moment corrected by the internal wedge sum. It is not an unrestricted reconstruction theorem.

## Replay

On Paley 7, switch sets {0,1,2} and {0,1,3} give cycle-count tuples (8,9,12,9,4) and (8,9,12,5,0), listing lengths 3 through 7. The replay checks all 128 cuts of Paley 7 and all 13,096 quartet coefficients across Paley 7, 11, 19 and 23.

```python
from itertools import combinations, permutations

checks = 0
for n in (7, 11, 19, 23):
    squares = {i*i % n for i in range(1,n)}
    S = [[0 if i == j else (1 if (j-i)%n in squares else -1)
          for j in range(n)] for i in range(n)]
    def w(i,x,j): return S[i][x]*S[x][j]
    total = 0
    for Q in combinations(range(n),4):
        a,b,c,d = Q
        X = sorted(set(range(n))-set(Q))
        W = sum(w(i,x,j) for i,j in combinations(Q,2) for x in Q if x not in (i,j))
        T = sum(S[x][a]*S[x][b]*S[x][c]*S[x][d] for x in X)
        D = sum(w(i,x,j)*w(k,y,l) for i,j,k,l in ((a,b,c,d),(a,c,b,d),(a,d,b,c))
                for x in X for y in X if x != y)
        assert D == 3-W-3*T
        total += D
        checks += 1
    from math import comb
    assert total*(n-2) == comb(n,4)*(3*(n-2)-21)
    if n == 7:
        counts = {}
        for mask in range(1<<n):
            E = [(-1 if mask>>i&1 else 1) for i in range(n)]
            def cycles(k):
                return sum(all(S[i][j]*E[i]*E[j] == 1 for i,j in zip(P,P[1:]+P[:1]))
                           for V in combinations(range(n),k)
                           for R in permutations(V[1:]) for P in [(V[0],)+R])
            counts[mask] = tuple(cycles(k) for k in (3,4,5,6,7))
        assert counts[7][0] == counts[11][0] == 8
        assert [counts[m][3] for m in (7,11)] == [9,5]
        assert counts[7][4] != counts[11][4]
        print(counts[7], counts[11])
print(checks)
```
