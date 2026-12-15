# A divisor-labelled Petersen cut and the six-seam shell mask

Two different extensions of the [nine-clock seam law](https://github.com/eliottcassidy2000/math/blob/b4d85904c04a86c0383df564c07480efe31b8291/research/paley-nine-petersen-seam-and-vertex-degree-laws.md). The first uses the actual old divisor labels. The second weights the resumed Berggren shell rotation. Neither identifies a prime or a numerical divisor with a shell height.

## 1. The 7+3 divisor split really induces a tree and an independent triple

For distinct primes p,q,r, the [archived duck decoder and trijection](https://github.com/eliottcassidy2000/math/blob/1b85e96e02dfa37c0b5fdb135ede00913d620756/05-knowledge/results/trijection_reset_20261020/arithmetic.md#5-the-ten-letter-geometric-map-has-an-exact-symmetry-obstruction) put the ten proper nontrivial divisors of p²qr on the duads of {0,P,Q,R,∞}. The three nonsquarefree divisors p²,p²q,p²r are P∞,Q∞,R∞. This is the tagged prime copy in F=U+S, not the original set of prime divisors. [Littlewood independently obtained the same graph and crossing counts](https://github.com/eliottcassidy2000/math/blob/7d1a0134867c99ce66898b5cc23e6b01dd46f2d8/research/petersen-divisor-nested-seams-and-gilbreath-half-wheel.md). Use disjointness of duads, not divisibility, for adjacency.

The nonsquarefree triple is independent. The squarefree side consists of the center 0∞, the three duads on P,Q,R, and the three duads 0P,0Q,0R. Label the three arms by i=P,Q,R. Write u_i for the complementary pair in {P,Q,R} excluding i, v_i for 0i and w_i for i∞. The internal edges are exactly center–u_i–v_i. Thus the squarefree side is a subdivided claw, not just a set of seven. Each w_i joins u_i and the two v_j with j≠i. Exchanging q,r preserves this marked graph. Full divisor complementation does not become a graph symmetry by this argument.

In a uniform spanning tree of this Petersen graph let B count switches between the two sides. Give those nine edges weight z and the other six weight 1. Ground the center in the weighted matrix-tree determinant. Simultaneous permutation of the arms splits its nine-dimensional grounded Laplacian into the constant mode and two copies of the standard mode, each using coordinates (v,u,w). Both matrices have diagonal (1+2z,2+z,3z) and off-diagonal v-u=−1, u-w=−z. The v-w entry is −2z on constants and +z on the standard mode. The determinants are z(3+2z) and z(3+14z+3z²), respectively. Therefore

    E z^B = z³(3+2z)(3+14z+3z²)² / 2000.

Equivalently B is 3 plus one Bernoulli(2/5) and two independent Bernoullis of each parameter (1 ± √(2/5))/2, all independent in this representation of the count. This is not independence of physical edges. The squarefree side remains connected with probability 27/2000. When it does, its internal tree is the fixed subdivided claw and each of the three tagged primes independently attaches to one of its three eligible neighbors, uniformly. Independent exhaustive replay of the 5005 choices of nine edges yields counts 27,270,810,680,195,18 at B=3,…,8. This is a uniform tree *of the Petersen graph* (also the conditional internal law in the nine-clock when that Petersen stays connected), not the unconditional restriction of a larger tree.

## 2. Averaging minimal repairs can hide every sample's shell discrepancy

Use the [full exchange graph KG(6,2)](https://github.com/eliottcassidy2000/math/blob/0d8544b5afd1590091fe17849e9db764a984969a/research/paley-nine-duad-exchange-six-petersens-and-final-spheres.md). For a fixed marked repair T, let C_i be its seam count for the deletion of symbol i. Every edge joins disjoint duads, hence crosses precisely four of the six seams, namely those named by the union of its endpoint duads. Thus Σ C_i=56 for every T. Equivalently 14−C_i is the degree of symbol i in the multigraph obtained by sending each switch to the complementary duad. In particular the C_i are exchangeable with mean 28/3. The given marginal law has variance 94/45, so the covariance matrix is (188/75)(I−J/6). The centered vector is isotropic on the zero-total subspace, not a set of independent counts.

Choose an ordering of the six symbols as shell-index phases modulo 6. Apply the [weighted shell mask criterion](https://github.com/eliottcassidy2000/math/blob/abda536eb8a403df5a1ab3f3c85884d54b55e89c/research/weil-berggren-shell-periodic-mask-exact-cancellation.md) on the rank-one −3 clock. The rotation is irrational and its signed endpoint step k₀ is odd. In the averaged mask all weights are 28/3, so the averaged centered discrepancy is bounded. If 3 does not divide k₀, a fixed mask is bounded iff all six weights coincide. No repair has that property, since 6 does not divide 56. Every fixed repair in this case also has divergent length-averaged mean square. These claims refer to holding one repair fixed across shells, not redrawing repairs at each step.

If 3 divides k₀, boundedness instead requires C_i=C_(i+3) for i=0,1,2. Exactly 80,454,561 of the 7,688,671,875 marked repairs meet this test, so the probability is 26,818,187 / 2,562,890,625 (about 1.046%). This is the alternate endpoint-shift case of the shell criterion. No assertion about divisibility of the actual k₀ is needed for the two-case statement.

For exact counting give a switch of support A (the four symbols in its endpoint union) weight ∏_(i=0)^2 X_i^([i∈A]−[i+3∈A]). The constant term of the grounded determinant counts the bounded repairs. Each exponent is between −9 and 9 by the seam law, so averaging over sixteenth roots in the three variables counts precisely this term. The CRT and independent third residue are replayed below. The total count is 9⁵5⁹/15: the adjacency eigenvalues 6,−3,1 have multiplicities 1,5,9, also obtained directly from A²=3I−2A+3J. Matrix-tree is sufficient here; compare [Burton and Pemantle on transfer impedance](https://arxiv.org/abs/math/0404048) for general spanning-tree edge laws.

## Exact constant-term replay

```python
from itertools import combinations, product

V = list(combinations(range(6), 2))
E = []
for i,j in combinations(range(15), 2):
    A = set(V[i]) | set(V[j])
    if len(A) == 4:
        E.append((i,j,tuple((k in A)-(k+3 in A) for k in range(3))))

def det(A,p):
    d = 1
    for i in range(14):
        j = next((j for j in range(i,14) if A[j][i]), None)
        if j is None:
            return 0
        if i != j:
            A[i],A[j] = A[j],A[i]
            d = -d
        b = A[i][i]
        d = d*b % p
        inv = pow(b,-1,p)
        for j in range(i+1,14):
            c = A[j][i]*inv % p
            if c:
                for k in range(i+1,14):
                    A[j][k] = (A[j][k]-c*A[i][k]) % p
    return d

def residues(p,g):
    w = pow(g,(p-1)//16,p)
    assert pow(w,8,p) == p-1
    W = [pow(w,j,p) for j in range(16)]
    s = 0
    for a,b,c in product(range(16),repeat=3):
        L = [[0]*14 for _ in range(14)]
        for i,j,(r,t,u) in E:
            x = W[(a*r+b*t+c*u)%16]
            L[i][i] = (L[i][i]+x)%p
            if j != 14:
                L[j][j] = (L[j][j]+x)%p
                L[i][j] = L[j][i] = (L[i][j]-x)%p
        term = det(L,p)
        if a == b == c == 0:
            total = term
        s = (s+term)%p
    return s*pow(4096,-1,p)%p,total

P,Q,R = 65537,786433,7340033
a,b = residues(P,3)
c,d = residues(Q,10)
e,f = residues(R,3)
assert (a,b,c,d,e,f) == (40662,2109,238395,502867,7054231,3657324)
n = a+P*((c-a)*pow(P,-1,Q)%Q)
total = 9**5*5**9//15
assert 0 <= n <= total < P*Q and n == 80454561 and n%R == e
assert [total%p for p in (P,Q,R)] == [b,d,f]
```

The old divisor decoder supplied actual geometry, the Petersen seam law supplied a tree statistic and a root-filter cutoff, and the rotation mask supplied a test of which samples cancel. In particular an average that glues does not certify any individual gluing. None of the counts is a claim about the distribution of prime gaps.
