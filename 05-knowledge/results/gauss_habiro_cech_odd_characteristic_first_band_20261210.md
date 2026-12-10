# Odd-characteristic Habiro Čech component cohomology: parity shifts the first class

Take the curved-model cover t↦t^(p^e)+ut, for p odd and p∤e. Let X be the realization of the Čech nerve after taking the set of connected components at each level. The [component formula](https://github.com/eliottcassidy2000/math/commit/98181f2aac07f040e7834acd1722066900ecc6bc) identifies this simplicial set with BW/H, where W=(F_(p^e),+) and H=F_(p^e)^×⋊C_e. This extends the [mod-2 first-class calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1796925190555559).

Put d=e(2p−3). The first positive F_p cohomology of X is one-dimensional, in degree d if e is odd and d+1 if e is even. More precisely, for 0≤j<2(p−1),
```
dim H^(d+j)(X,F_p) = [s^(e−j)] (1/e) Σ_(l|e) φ(l)(1−(−s)^l)^(e/l),
```
with a negative exponent giving zero. The degree shift is the sign of a Frobenius cycle acting on the exterior generators, not a change in the scalar-weight threshold. The fundamental group is still zero: its generators and two-simplex relations give W_H, and any scalar different from 1 kills the coinvariants. The claim is about the component nerve, not étale or solid descent cohomology of the ring.

## Digit carries and exterior signs

Normalized chains of the simplicial quotient are coinvariants of normalized chains upstairs: degeneracy is preserved and reflected by a group orbit. Dualizing gives invariant cochains. Since |H|=(p^e−1)e is prime to p, averaging is exact. Therefore the cohomology is H*(BW,F_p)^H. For this elementary abelian group W, the cyclic resolution and Künneth give the polynomial algebra on the degree-two Bocksteins of degree-one classes tensored with the exterior algebra on the degree-one classes. Naturalness of the Bockstein lets the two sets of generators carry the same H-representation.

Extend scalars to a splitting field for the multiplicative action and use indexed degree-one eigenvectors x_i and their degree-two Bocksteins y_i, 0≤i<e. The scalar weights are p^i up to a common sign; Frobenius cycles the lines. Rescale a cyclic basis to make this action a pure cyclic permutation: its product of scalars around the cycle is 1 because the Frobenius generator has order e. Cyclic direction and common weight sign have no effect on invariance.

A monomial has a polynomial multi-exponent a_i and an exterior indicator ε_i∈{0,1}. Put n_i=a_i+ε_i. Scalar invariance means Σ n_i p^i≡0 mod (p^e−1). Its degree is 2Σ n_i−Σε_i. In a nonconstant invariant monomial, repeatedly carry p entries of weight p^i to one of weight p^(i+1), wrapping cyclically at the last position. The number of entries drops by p−1 each time, remains positive, and terminates at digits 0≤n_i≤p−1 having the same divisibility condition. Their positive weighted sum can only be p^e−1, so every terminal digit is p−1. Thus Σ n_i=e(p−1)+(p−1)r with r≥0, and if r=0 then every n_i=p−1 already. The degree is at least d; if r≥1, it is at least d+2(p−1).

Throughout the stated first band it follows that all n_i=p−1 and monomials are indexed precisely by the e−j exterior positions. Their span carries the (e−j)-th exterior power of the regular permutation representation of C_e: the polynomial complements permute without sign and only reordering exterior variables contributes a sign. The signed permutation form shows the invariant dimension is independent of the odd coefficient characteristic here: each orbit contributes one exactly when its sign around the orbit is +1. Consequently it may be computed in characteristic zero by the usual average trace. For a rotation consisting of e/l cycles of length l, the generating function of exterior traces is (1−(−s)^l)^(e/l); there are φ(l) such rotations. This proves the formula.

At j=0 the top exterior generator has sign (−1)^(e−1). If e is even this loses the entire first scalar class. At j=1 the missing exterior position runs through a single signed orbit with total sign +1, since the generator's e-th power is the identity. This gives a single fixed class in degree d+1.

## Exact small replay

```python
from itertools import combinations
from math import gcd
from fractions import Fraction

def invariants(e,k):
    if k<0 or k>e: return 0
    total=0
    for j in range(e):
        for S in combinations(range(e),k):
            T=[(s+j)%e for s in S]
            if tuple(sorted(T))!=S: continue
            total+=(-1)**sum(T[i]>T[h] for h in range(k) for i in range(h))
    assert total % e == 0
    return total//e

assert [invariants(2,2-j) for j in range(4)] == [0,1,1,0]
assert [invariants(3,3-j) for j in range(4)] == [1,1,1,1]
assert [invariants(4,4-j) for j in range(4)] == [0,1,1,1]
# In particular p=3,e=2 starts in degree 7 and p=5,e=3 in degree 21.
```
The averaging step does not apply when p divides e; no wild-Frobenius case is asserted here.
