# Two hidden pairs: the third comparison type drops out at 26 sites

This continues the [ten-site cut result](https://github.com/eliottcassidy2000/math/blob/e5a28994492fc82104716ddd233a9bb0cd6192ea/research/two-hidden-pairs-ten-sites-optimal-mixed-parity-bank.md) and its [Fourier rigidity proof](https://github.com/eliottcassidy2000/math/blob/a6fcdb3e6c09eaccb725b88cb50257ee63b486d8/research/two-hidden-pairs-ten-sites-excluded-layer-fourier-proof.md). Two disjoint hidden pairs are queried by whether a cut splits at least one pair. Bank distance is the minimum Hamming distance between two different hidden matchings.

**Finite exact result.** For each n=26,…,120, just two labeled comparison types certify the optimum: (4) and (2,2,2), in the notation of the ten-site paper. They have strictly positive dual weights. Every optimal bank, even an unsymmetrized one, uses exactly the two indicated cut sizes. The two sizes need not be adjacent: at 26 they are 9 and 13, and at 34 they are 14 and 17. The ratio at 26 is 128418/513475. The triple (3,2) is strictly slack at these optima, rather than surviving in the dual with a small weight.

There is an earlier one-rung cancellation: n=23 and 24 have the same ratio 512/2047. At n=24 the dual (778,162,1463)/2403 ties cuts 8,9,12, but the unique invariant optimal cut mixture on those three is (33,0,56)/89. Hence *no* optimal bank uses size 9, although it passes the sharp dual test. One must check the primal normalization and all three binders. At 25 all three primal weights are positive again.

## Certificates

Type indices 0,…,7 are (4),(3,2),(2,2,2),(5),(4,2),(3,3),(3,2,2),(2,2,2,2). Let D(k,t) be twice the coefficient of X^k in
```
(1+X²)^2(1+X)^(n−4) − (1+X)^(n−sum(t)) ∏[c∈t](1+X^c).
```
Indeed each hidden matching alone is uncut on the first set of subsets and both are uncut on the second. Symmetric difference supplies the factor two. Divide by binom(n,k). Relabeling makes each type row uniform over its orbit. The primal mixture is a probability on cut sizes, the dual on comparison types. A strict dual slack at a size forbids that size in any optimum, since the dual averages uniformly over labelings.

For n=23,24,25 the cut triples, dual weights (not normalized), and primal weights are:
```
23 7 8 11 512/2047 30 2 57 11 22 56
24 8 9 12 512/2047 778 162 1463 33 0 56
25 8 9 12 84864/339325 4636 82 8855 2574 2431 8568
```
The primal and dual equalities are linear, so these data and the coefficient formula suffice to check the three rungs. At n=24 the three normalized binder equations have a unique solution on the tied support (equivalently, the cross product of the two column-difference rows has nonzero coordinate sum).

For the two-support regime the exact replay checks **every** cut size and **every** comparison type, as well as strictness off the named supports. The pair array is a list of proposed supports, not an LP solver or an assumption.

```python
from math import comb
from fractions import Fraction as F
from functools import cache
T=[(4,),(3,2),(2,2,2),(5,),(4,2),(3,3),(3,2,2),(2,2,2,2)]
K=[[9,13],[10,13],[10,14],[11,14],[12,15],[12,15],[13,16],[13,14],[14,17],[14,15],[15,16],[15,16],[15,16],[16,17],[16,17],[17,18],[17,18],[18,19],[18,19],[19,20],[19,20],[20,21],[20,21],[21,22],[21,22],[21,22],[22,23],[22,23],[23,24],[23,24],[24,25],[24,25],[25,26],[25,26],[26,27],[26,27],[27,28],[27,28],[28,29],[28,29],[28,29],[29,30],[29,30],[30,31],[30,31],[31,32],[31,32],[32,33],[32,33],[33,34],[33,34],[34,35],[34,35],[35,36],[35,36],[36,37],[36,37],[36,37],[37,38],[37,38],[38,39],[38,39],[39,40],[39,40],[40,41],[40,41],[41,42],[41,42],[42,43],[42,43],[43,44],[43,44],[44,45],[44,45],[45,46],[45,46],[45,46],[46,47],[46,47],[47,48],[47,48],[48,49],[48,49],[49,50],[49,50],[50,51],[50,51],[51,52],[51,52],[52,53],[52,53],[53,54],[53,54],[54,55],[54,55]]
def choose(n,k):
    return comb(n,k) if 0<=k<=n else 0
@cache
def coef(n,k,p):
    a=[1]
    for c in p:
        a=a+[0]*c
        for j in range(len(a)-1,c-1,-1):
            a[j]+=a[j-c]
    return sum(v*choose(n-sum(p),k-j) for j,v in enumerate(a))
def pay(n,k,p):
    return F(2*(coef(n,k,(2,2))-coef(n,k,p)),choose(n,k))
for n,(i,j) in enumerate(K,26):
    a,b,d,e=(pay(n,k,T[t]) for k in (i,j) for t in (0,2))
    z=a-b-d+e
    q,w=(e-b)/z,(e-d)/z
    v=q*a+(1-q)*b
    assert 0<q<1 and 0<w<1
    for k in range(1,n//2+1):
        score=q*pay(n,k,T[0])+(1-q)*pay(n,k,T[2])
        assert score == v if k in (i,j) else score < v
    for t,p in enumerate(T):
        score=w*pay(n,i,p)+(1-w)*pay(n,j,p)
        assert score == v if t in (0,2) else score > v
    if n==26:
        assert v==F(128418,513475) and w==F(715,1786)
```

## Structural dictionary

The boundary shift from three live types to two is the comparison-bank analogue of using a second projection only on the surplus in [Ye–Zhang's pivot model](https://github.com/eliottcassidy2000/math/blob/36651d89ff806535b661883ee7e803caf13e613a/research/shannon-polynomial-projection-pivot-cut-reconstruction.md). At 24, the extra option is not detectable by its own slack: it disappears only when coupled to the other two tight equations. That is the same logical distinction as a normalized marked-center trace versus a pair of reduction views. The recurrence for the coefficient traces is a low-width Ferrers/Pascal staircase obtained by a shift-and-add for each component. A named partner comparison survives the change while the intermediate three-site strand drops out, as in the nine-clock shore/partner distinction. The computation does not yet prove an all-n cutoff, nor labeled rigidity in the two-type regime.
