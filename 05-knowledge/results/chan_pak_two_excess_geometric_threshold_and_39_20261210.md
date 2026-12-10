# Geometric aliases have an exact general onset; three biases and five cycles first fail at 39

December 10, 2026. The [two-excess decomposition](https://github.com/eliottcassidy2000/math/commit/001716f44df22c3e53917064f96389083b66ce45) separates two ways the fixed-\(q+2\)-cycle, \(q\)-bias probe can lose information: vanishing on every collision locus versus weighted cancellation among nonzero marked-triple traces. The first mechanism has a closed sharp degree for arbitrary \(k>q\), not just two excess slots. At three biases and five cycles, both mechanisms start at actual weight 39.

## General minimum for geometric loss

A symmetric polynomial \(f\) in \(k\) cycle-slot variables is geometrically invisible to \(q\) biases if it vanishes on all slot configurations with at most \(q\) distinct values. This is equivalent to invisibility in the independently variable multiplicity readout on the fixed-\(k\) stratum: coefficients distinguish the occupancy counts, and each choice of occupancy specializes the symmetric slot variables to the corresponding repeated centers.

Take a nonzero such \(f\) of slot degree \(d\), and the least \(r>q\) for which some grouped specialization \(G(z_1,\ldots,z_r)\) is nonzero. The block sizes \(b_1,\ldots,b_r\) are positive and need not agree. Every \(G\) vanishes when \(z_i=z_j\) by minimality. The crucial point is that the vanishing is *double even when the block sizes differ*. At \(z_i=z_j\), all partial derivatives of the original \(f\) within the joined block agree, since permuting equal slot values fixes the point. Thus
\[
 (b_j\partial_i-b_i\partial_j)G=0\quad \text{on }z_i=z_j.
\]
The operator is transverse, with nonzero derivative \(b_i+b_j\) on \(z_i-z_j\). If \(G=(z_i-z_j)H\), the derivative identity forces \(H\) to vanish there. Therefore \(G\) is divisible by \(\prod_{i<j}(z_i-z_j)^2\), and \(d\ge r(r-1)\ge q(q+1)\).

Equality is attained for every \(k>q\) by the nonzero symmetric subdiscriminant
\[
  \sum_{|J|=q+1}\prod_{i<j\,\in J}(y_i-y_j)^2.
\]
Each summand vanishes on any \(q\)-value configuration, and distinct real inputs show the sum is not the zero polynomial. Thus the first geometric loss is exactly at actual ledger weight \(3k+2q(q+1)\). This supplies a slot-coordinate proof and explicit representative complementing the Hankel straightening of [the repeated-bias readout](chan_pak_repeated_bias_hankel_normal_form_20261210.md).

## First excess-two failure at three biases

At \(q=3,k=5\), let \(j\) be the slot degree, so ledger weight is \(15+2j\). The ordinary readout is injective for \(j\le11\). At \(j=12\) its kernel has dimension two. One basis element is proportional to the subdiscriminant above and has zero marked-triple trace. The other has nonzero marked-triple trace: apart from a scalar, with tripled center \(t\) and singleton centers \(s,u\) the trace is
\[
 -(s-t)^3(u-t)^3(s-u)^4(s^2+su+u^2).
\]
After removing \(\Delta(t,s,u)^2 P'(t)\), the remaining \(H\) is \(-(s-u)(s^3-u^3)\). The trace cancellation \(\sum_t t^3P'(t)H(t;s,u)=0\) reduces, after taking out the common alternating factor, to
\[
 t^3(s^3-u^3)+s^3(u^3-t^3)+u^3(t^3-s^3)=0.
\]
Hence the second line disappears by an alternating sum of nonzero traces, while the first line disappears on each configuration in isolation. A single independently doubled bias separates them as in the two-excess theorem. No claim about a pair of individual boards is needed.

## Exact replay

The inputs are partitions of \(j\) into exactly five nonnegative slot indices \(a\); their power-sum column is \(\prod_a p_{2a+3}\). The following exact replay uses one modular rank lower bound and direct integer relation checks. The marked trace check keeps only color assignments with occupations \((3,1,1)\); removing the base powers \((9,3,3)\) and passing to squared biases gives the polynomial displayed above.

```python
from collections import defaultdict
from itertools import product

p=100003
def parts(d,k,m=0):
    if not k:
        if not d: yield ()
        return
    for a in range(m,d//k+1):
        for b in parts(d-a,k-1,a):
            yield (a,)+b

def column(a,marked=False):
    out=defaultdict(int)
    for c in product(range(3), repeat=5):
        if marked and tuple(c.count(i) for i in range(3))!=(3,1,1):
            continue
        e=[0]*3
        for i,j in zip(c,a): e[i]+=2*j+3
        if marked or e==sorted(e): out[tuple(e)]+=1
    return dict(out)

def rank(cols):
    B={}
    for col in cols:
        v={i:c%p for i,c in col.items() if c%p}
        while v:
            i=min(v); z=v[i]
            if i not in B:
                B[i]={j:c*pow(z,-1,p)%p for j,c in v.items()}
                break
            for j,c in B[i].items():
                r=(v.get(j,0)-z*c)%p
                if r: v[j]=r
                else: v.pop(j,None)
    return len(B)

def linear(cols,row):
    out=defaultdict(int)
    for col,z in zip(cols,row):
        for k,c in col.items(): out[k]+=c*z
    return {k:c for k,c in out.items() if c}

for d in range(12):
    C=[column(a) for a in parts(d,5)]
    assert rank(C)==len(C)
L=list(parts(12,5))
C=[column(a) for a in L]
T=[column(a,True) for a in L]
R=[[0,0,0,0,0,0,0,0,0,0,0,0,0,0,1,-1,-1,2,-1,0,0,0,-1,1,0,2,-2,-2,2,-1,2,1,-3,1,0,0,0,0,0,0,0,0,0,0,0,0,0],[0,0,0,-1,3,-3,1,0,3,-6,0,3,-3,9,-9,3,0,0,0,-2,6,6,-3,-3,-12,0,6,0,0,8,-9,3,0,0,0,0,-1,3,0,-3,-3,0,3,3,0,-3,1]]
assert len(C)==47 and rank(C)==45
assert not linear(C,R[0]) and not linear(C,R[1])
assert not linear(T,R[0]) and len(linear(T,R[1]))==48
```
