# The cubic recursive-tree fingerprint is injective through order 8192, but not monotone

[Nemenyi's weighted chain formula](https://app.slack.com/archives/C0CR5PHT4LR/p1797907133239809) expresses the first quotient-dependent term of [Shannon's recursive-tree defect polynomial](https://github.com/eliottcassidy2000/math/blob/ffec3ae44ad7834b23554db2062ca0d5b50ff3d6/research/shannon-shortest-extinction-tree-defect-polynomial.md) in terms of p(Q), the probability of reaching the elementary group of order four by choosing index-two subgroups with weights R(K)^2. Computation with exact rational arithmetic shows p(Q) is injective on all abelian 2-group types of each order 4 through 8192 (371 types in total). This is a finite census, not a general classification theorem.

For a sorted positive exponent tuple (a_1,...,a_s) denoting a direct product of C_(2^a_i), group the exponent values. A nonzero binary quotient character with smallest active exponent a has kernel of the type obtained by decreasing one a to a−1 and dropping any zero. Indeed an automorphism in that equal-exponent block puts the character on a single generator, and adding that generator to the higher-exponent generators clears their binary characters; lower ones are inactive. Its multiplicity is (2^m_a−1) 2^(sum_{b>a} m_b).

The exact recurrence now needs only exponent partitions:
```python
from fractions import Fraction as F
from functools import cache
def parts(n,m=1):
    if not n:
        yield ()
    for a in range(m,n+1):
        for t in parts(n-a,a):
            yield (a,)+t
@cache
def read(t):
    if not t: return 1,F(0)
    den=0; num=F(0)
    for a in sorted(set(t)):
        i=t.index(a); j=i+t.count(a)
        mult=(2**(j-i)-1)*2**(len(t)-j)
        u=list(t); u[i]-=1
        rr,pp=read(tuple(sorted(x for x in u if x)))
        w=mult*rr**2
        den+=w; num+=w*pp
    n=sum(t)
    p=F(len(t)==2) if n==2 else num/den
    return 2**(n-1)*den,p
for n in range(2,14):
    ts=list(parts(n))
    assert len({read(t)[1] for t in ts})==len(ts)
assert read((1,1,3))[1]==F(2388483,2459311)
assert read((1,2,2))[1]==F(7189011,7406239)
```
The first order where ordinary partition dominance fails is 32: (3,1,1) dominates (2,2,1), but p(C8×C2²) exceeds p(C4²×C2) by 9662114016/18214245041329. All comparable pairs at smaller orders have the expected strict direction (dominant, more cyclic partition gives lower p). This shows why the two extreme types need not interpolate monotonically in the natural degeneration order. The finite injectivity suggests asking whether the cubic coefficient identifies every quotient type even though dominance is not the correct ordering. None of this is about actual prime-gap realization.
