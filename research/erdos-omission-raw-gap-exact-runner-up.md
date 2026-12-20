# The second-smallest raw seam gap has two exact words from depth 19

[Shannon's sharp depth-19 minimum](https://github.com/eliottcassidy2000/math/blob/2885d8317202a5bbd9401f3cd16c75f4b6e7c6f7/research/shannon-erdos-dyadic-raw-gap-sharp-start-depth-nineteen.md) uses a four-row lower comparison. One additional comparison row proves the exact **runner-up**. For every repeat/switch length L≥17, the second distinct positive raw magnitude is attained at exactly two words, both starting at mark (1,0):
```
B B A B^(L−5) A B,     B B A B^(L−8) A B B A B.
```
At L=16 these two give the actual minimum, not the runner-up, so the onset is sharp. The second magnitude is 16 times the first coordinate of (0,4,0) B B A B^(L−5); it too obeys the cubic carry recurrence. This is the raw read, not the normalized projective gap.

## A second comparison row

In the coordinates (u,v,z=u+w), the two maps are A(u,v,z)=(4u,6v,4u+v) and B(u,v,z)=(v,4z,4u+v). Write C_n=(0,4,0)B^n and D_n=(0,4,0)B B A B^(n−3). At length n exclude the four particular words, all from mark (1,0),
```
B^n, and B^(n−j−1) A B^j,  j=0,1,2 .
```
These four form the first comparison family. Every other positive row dominates D_n componentwise for n≥15. At n=15 the only equality patterns relative to D_n apart from 000 are 111 for BBA B^12, and 001,010,100 for BBA B^(11−j) A B^j with j=0,1,2 respectively. This is a finite check.

For the induction, D_(n+1)<4D_n and D_n<4^(n−2) componentwise, and A(D_n)≥D_(n+1) with equality only in the third coordinate. Positive children emerging from a sparse row have every coordinate at least 4^n by Shannon's sparse comparisons. The off-family children from the four exclusions are B applied to the j=2 word and A applied to each of the three j-words. All four strictly exceed D_(n+1) componentwise. These inequalities between C, D and their fixed linear images follow by checking n=15,16,17: the comparisons then propagate since every involved difference obeys x_(n+3)=4x_(n+1)+16x_n. The absolute bound D_n<4^(n−2) propagates using D_(n+1)<4D_n. The three equality bits relative to D_n update exactly as for C: (0,0,U∧V) on A, (V,Z,U∧V) on B. Consequently the first coordinate equals (D_n)_u outside the first family only at BBA B^(n−3) and BBA B^(n−6) A B B. In the first family the j=0 and 1 rows have first coordinate strictly above D_n; C_n and j=2 are strictly below it, as checked at the same three depths and propagated.

## Why the tail read must be AB

Use Shannon's suffix reduction with target now 16(D_(L−2))_u. For terminal A with positive prefix at length n=L−1 use 4(C_n)_v. For terminal AB^j, j=2,…,5, use, in order, 160(C_n)_u+16(C_n)_v, 160(C_n)_v, 896(C_n)_u+64(C_n)_v, 2304(C_n)_u+1280(C_n)_v, with n=L−j−1. For a terminal run of six or more B's, use 640(C_n)_z+576(C_n)_v at n=L−6. All these lower bounds strictly exceed the target, again by the three consecutive base checks and the common cubic recurrence. For sparse prefixes the bounds from the signed suffix table dominate as well, using D_n<4^(n−2): the required comparisons reduce respectively to minimum factors 8 for pure-u followed by A, then 16, 64, 64, 1280, 576 times 4^n for the other cases (ignoring zero reads); the target upper factors in those latter five cases are 4,16,64,256,256. Thus for L≥21 every second-minimum witness ends in AB. Its raw magnitude is precisely 16u of its prefix at length n=L−2. The comparison and equality bits give the two claimed words.

## Integer replay

The following finite checks complete the base and bridge L=17,…,20. All of the induction comparisons reduce to elementary coordinate operations; the loop at the end makes the three consecutive sign checks explicit.

```python
A=lambda q:(4*q[0],6*q[1],4*q[0]+q[1])
B=lambda q:(q[1],4*q[2],4*q[0]+q[1])
starts=((4,0,4),(0,4,4),(0,4,0))
def power(x,k):
    for _ in range(k): x=B(x)
    return x
def C(n): return power(starts[2],n)
def D(n): return power(A(C(2)),n-3)
def band(n,j): return power(A(C(n-j-1)),j)
def cw(n,j): return 'B'*(n-j-1)+'A'+'B'*j
def dw(n,j): return 'BBA'+'B'*(n-j-4)+'A'+'B'*j
def secondwords(n):
    return {(2,'BBA'+'B'*(n-5)+'AB'),(2,'BBA'+'B'*(n-8)+'ABBAB')}
def visit(q,n,w):
    yield n,w,q
    if n<20:
        yield from visit(A(q),n+1,w+'A')
        yield from visit(B(q),n+1,w+'B')
min2={}
for c,start in enumerate(starts):
    for n,w,x in visit(start,0,''):
        u,v,z=x
        if n==15 and u and v and not (c==2 and w in
                {'B'*n,*(cw(n,j) for j in range(3))}):
            assert all(a>=b for a,b in zip(x,D(n)))
            mask=tuple(int(a==b) for a,b in zip(x,D(n)))
            want={(2,'BBA'+'B'*(n-3)):(1,1,1),
                  (2,dw(n,0)):(0,0,1),(2,dw(n,1)):(0,1,0),
                  (2,dw(n,2)):(1,0,0)}.get((c,w),(0,0,0))
            assert mask==want
        if n<16: continue
        d=abs(2*z-3*v)
        if not d: continue
        best=min2.setdefault(n,{})
        if len(best)==2 and d>max(best): continue
        best.setdefault(d,set()).add((c,w))
        if len(best)>2: del best[max(best)]
for n in range(17,21):
    vals=sorted(min2[n]); assert vals[1]==16*D(n-2)[0]
    assert min2[n][vals[1]]==secondwords(n)
assert min2[16][min(min2[16])]==secondwords(16)
assert max(D(15))<4**13
for n in range(15,18):
    c=C(n); d=D(n); dn=D(n+1)
    assert all(x<4*y for x,y in zip(dn,d))
    assert all(x>y for x,y in zip(A(d)[:2],dn[:2]))
    assert A(d)[2]==dn[2]
    off=[A(band(n,j)) for j in range(3)]+[B(band(n,2))]
    assert all(all(x>y for x,y in zip(row,dn)) for row in off)
    assert c[0]<d[0] and band(n,2)[0]<d[0]
    assert all(band(n,j)[0]>d[0] for j in (0,1))
    u,v,z=c
    lower=(4*v,160*u+16*v,160*v,896*u+64*v,
           2304*u+1280*v,640*z+576*v)
    targets=tuple(16*D(n+k)[0] for k in (-1,1,2,3,4,4))
    assert all(x>y for x,y in zip(lower,targets))
```

Archive transfers: the [atlas's named coordinate test](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) allows a comparison to become exact only on the needed coordinate. [Perron versus the recurrence](https://github.com/eliottcassidy2000/math/blob/ef8078d1c875827d8c76053ad294ab6de096dd54/research/euler-omission-raw-gap-perron-arcsine-law.md) explains why an asymptotic scalar ranking alone would not certify a finite cutoff. The [marked dipole](https://github.com/eliottcassidy2000/math/blob/14f9b3fe1d42c9ba104ea9742e73fab53d3fd302/research/erdos-omission-raw-minimizers-marked-dipole-at-four-thirds.md) keeps locations and signs that the raw ranking erases.

Scope: the reference omission-host model only.
