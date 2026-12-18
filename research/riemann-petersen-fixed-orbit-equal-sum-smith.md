# Fixed modular Petersen boards can hide an order-12 lifting defect

This applies the [balanced-cut fixed-class question](https://github.com/eliottcassidy2000/absolute-shtuka/blob/88abc4e01c91a3b9084dab90aa3d3e3b3cf32f25/sources/balanced-cut-fixed-class-exact-lift-obstruction.md)
to the [Petersen equal-sum lattice](https://github.com/eliottcassidy2000/abstract-structures/blob/a4126b3b22fa8f121ca4147fa590940d7fe90a51/translations/petersen-doily-equal-sum-torsion-seam.md).
This is an integer graph model, not a claim about arithmetic Frobenius.
Equal labels on a permutation orbit are allowed.

Use the Petersen vertices as 2-subsets of five elements, edges joining
disjoint pairs. Fix a permutation g of the five elements. An invariant
board assigns one label to each edge orbit, with all ten vertex sums
target T. For each vertex orbit take a representative v, and put in
entry (v,E) the number of edges in orbit E incident to v. The resulting
matrix B_g has full row rank. Its integral cokernel is cyclic, as
follows (d=1 means trivial):

| Type of g | Vertex orbits | Edge orbits | Cokernel order d |
|---|---:|---:|---:|
| 1+1+1+1+1 | 10 | 15 | 2 |
| 2+1+1+1 | 7 | 9 | 4 |
| 2+2+1 | 6 | 9 | 2 |
| 3+1+1 | 4 | 5 | 6 |
| 3+2 | 3 | 3 | 12 |
| 4+1 | 3 | 5 | 1 |
| 5 | 2 | 3 | 2 |

Take T=3, so the common board 1 supplies a fixed integral base. For
any q and any g-fixed board passing all vertex sums mod q, lift its
orbit labels to integers W and take the class of (3*1-B_g W)/q in
coker B_g. The class is well defined and vanishes iff there is a
g-fixed integer lift. It takes all gcd(q,d) classes of the q-torsion
subgroup equally often: q times this residual is zero in the cokernel;
and any q-torsion class can be represented by r with qr in the image,
which gives a board by adding a preimage of -qr to the all-one board.
Its kernel is the desired image of fixed integral lifts.

The ordinary Petersen condition is less demanding. If U is the
vector of the sizes of the vertex orbits then U^t B_g has twice
each edge-orbit size; hence r -> U^t r mod 2 on the cokernel is the
test for an ordinary lift. Except for type 4+1, U has an odd entry,
so that map is the nonzero map from Z/d to Z/2. Thus on the order-gcd
subgroup it detects the bit exactly when q is divisible by the full
2-part of d. A single transposition at q=2 has two equivariant classes
and both lift ordinarily. For type 3+2 at q=12, six equally sized classes
lift ordinarily, but only one lifts with the symmetry. At q=3 all three
classes lift ordinarily, only one equivariantly. A four-cycle is a
control: d=1 at every q. The same obstruction results hold for any T
divisible by 3 by changing the constant base. When g contains a 3-cycle,
an integer fixed board cannot have T not divisible by 3 (the vertex
given by the complementary pair is fixed and its three incident edges
rotate).

## Replay of the Smith data

For nonidentity types the following matrices are in the order of the
table (excluding the identity). For the identity the unsigned incidence
image is the even-total lattice, as in the linked note.
```
2+1+1+1: [[0,1,0,0,0,1,0,1,0],[1,0,1,0,0,0,0,0,1],[1,0,0,1,0,0,1,0,0],[0,1,0,0,2,0,0,0,0],[0,0,1,1,1,0,0,0,0],[0,0,0,0,0,1,2,0,0],[0,0,0,0,0,0,0,1,2]]
2+2+1: [[0,0,1,0,0,0,2,0,0],[0,1,0,0,1,0,0,0,1],[1,0,0,1,0,0,0,1,0],[0,0,1,0,0,2,0,0,0],[0,0,0,1,1,1,0,0,0],[0,0,0,0,0,0,1,1,1]]
3+1+1: [[1,1,0,0,1],[1,0,1,1,0],[0,1,1,1,0],[0,0,0,0,3]]
3+2: [[2,0,1],[1,2,0],[0,0,3]]
4+1: [[1,0,1,0,1],[0,1,0,2,0],[0,0,1,1,1]]
5: [[1,0,2],[1,2,0]]
```
These are obtained by listing each disjoint unordered pair of
2-subsets and following its permutation orbit. For each matrix the gcds
of all k-by-k minors are 1 for k less than full row rank, and at full
row rank are d. A short exact verifier for this last step:

```python
from itertools import combinations
from math import gcd
def det(A):
    if not A: return 1
    return sum((-1)**j*x*det([row[:j]+row[j+1:] for row in A[1:]])
               for j,x in enumerate(A[0]) if x)
def smith(B):
    ds=[1]
    for k in range(1,len(B)+1):
        d=0
        for I in combinations(range(len(B)),k):
            for J in combinations(range(len(B[0])),k):
                d=gcd(d,det([[B[i][j] for j in J] for i in I]))
                if d==1: break
            if d==1: break
        ds.append(d)
    return [ds[i+1]//ds[i] for i in range(len(ds)-1)]
```
