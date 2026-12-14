# The second-order escape graph has a rainbow pentagon read

The [marked-ray escape atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/10a9ca37d8e3ae8a50ff7f8f24e646e6c3449f24/cards/marked-ray-escape/README.md) keeps the full matrix of two-site escape probabilities, and extracts a pair-Gram trace to split the [five-direction scalar aliases](https://github.com/eliottcassidy2000/math/blob/6bcbd50ec817bf11cb161f341ed54f08754f4ce4/research/grassmann_five_direction_first_four_moment_alias_partition_gain_20261214.md). There is another read: forget the individual ray names, but keep the partition into rays and count pentagons touching each ray exactly once.

For each pair below, the difference in **rainbow pentagon count divided by \(q-1\)** equals the coefficient of \((z-1)^5\) in its scalar census difference:

| Field | Bank 1 \((\lambda,\mu)\) | Bank 2 | Rainbow pentagons per scale in banks 1, 2 | Signed coefficient |
|---:|---|---|---|---:|
| 23 | (3,4) | (3,7) | 76, 74 | −2 |
| 37 | (3,15) | (4,17) | 50, 52 | +2 |
| 37 | (4,5) | (5,8) | 52, 40 | −12 |

The five normals are always \(x,y,x+y,x+\lambda y,x+\mu y\). These are exact matches for the three pairs, not a claim that the scalar moment is always determined by rainbow pentagons. In the order-23 pair the ordinary unpartitioned closed-walk traces of lengths three, four and five all agree, including trace five divided by \(q-1\) equal to 14720. The rainbow condition breaks that tie. The partition can be recovered from the probability matrix itself: off-diagonal probabilities on the same ray are \(g^{d-1}\), strictly below both probabilities for two sites on different rays, with \(f=1-1/(q-1)>g=1-2/(q-1)>0\).

## Product constraint, without constructing the expanded graph

Use multiplicative addresses on each missing ray. From base ray \(i\) to base ray \(j\) the allowed ratios are
\[
 S_{ij}=\left\{\frac{\det(n_i,n_k)}{\det(n_j,n_k)}: k\ne i,j\right\}.
\]
This comes from requiring the difference of the two site vectors to lie on a third ray, which is exactly when their joint avoidance probability exceeds the basic distinct-ray value. The ratios are distinct and the inverse set is \(S_{ji}\). For any cyclic order \((i_1,\ldots,i_5)\) the possible lifts of a cycle are precisely the choices \(s_j\in S_{i_j,i_{j+1}}\) with product 1. Each has one lift per address of the initial vertex. Divide ordered closed walks by 10 for rotations and reversal. For the rainbow count use representatives beginning at ray 0 whose second ray has a smaller label than the last (the count itself does not depend on the labels). For the ordinary trace allow every cyclic ray walk, with repeats, and do not divide.

For the isolated partition signature \(1111,112,112,112,22\) in the earlier note, there is also a direct core check. A balanced connected selection has five edges on five vertices and no parallel edges (different labels would give different ratios). Its one simple cycle has length 3, 4 or 5. The two order-23 banks have respective counts \((96,72,20)\), \((96,72,18)\) in these core lengths, and the first order-37 pair has \((96,30,12)\), \((96,30,14)\). Thus in these examples the changed partition signature loses or gains only at a full five-vertex cycle; shorter cycle cores whose trees use all five vertices make no contribution to the difference. The full threshold-graph rainbow count includes other label profiles, so its value is not the raw count for this isolated signature.

```python
from itertools import permutations, product
from math import prod

def test(q, a, b):
    L = [(1,0),(0,1),(1,1),(1,a),(1,b)]
    def D(i,j):
        u,v=L[i]; x,y=L[j]
        return (u*y-v*x)%q
    def G(i,j):
        if i==j: return ()
        return tuple(D(i,k)*pow(D(j,k),-1,q)%q
                     for k in range(5) if k not in (i,j))
    def read(w):
        return sum(prod(s)%q==1 for s in
                   product(*(G(i,j) for i,j in zip(w,w[1:]+w[:1]))))
    r = sum(read((0,)+v) for v in permutations(range(1,5)) if v[0]<v[-1])
    traces = [sum(read(w) for w in product(range(5),repeat=k)) for k in (3,4,5)]
    return r,traces

assert test(23,3,4)==(76,[144,2012,14720])
assert test(23,3,7)==(74,[144,2012,14720])
assert [test(37,*w)[0] for w in [(3,15),(4,17),(4,5),(5,8)]]==[50,52,52,40]
```

Inheritance: the [Petersen–Singer choice of physical cycle](https://github.com/eliottcassidy2000/math/blob/ba1ddfbf4fa86895bb3aebc255c961d81619210f/research/petersen_singer_determinant_fermat_and_sierpinski_cell_weights_20261213.md) motivates distinguishing an actual all-ports passage from an ordinary trace containing backtracks. In the [base-five overlap carry](https://github.com/eliottcassidy2000/math/blob/ba1ddfbf4fa86895bb3aebc255c961d81619210f/05-knowledge/results/base5_phase_cut_fractal_and_tensor_carry_20261209.md), the transport is priced on marked phase ports before forgetting coordinates. The [Rule 30 derivative chart](https://github.com/eliottcassidy2000/math/blob/ba1ddfbf4fa86895bb3aebc255c961d81619210f/05-knowledge/results/rule30_six_bit_optimal_context_compression_20261209.md) similarly distinguishes a low-order observer with structure from low aggregate order alone. The geometric proof here is the explicit gain product, not the analogies.
