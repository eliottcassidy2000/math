# The two raw-gap minimizers stabilize at sharp seam depth 19

The [eventual exact pair](https://github.com/eliottcassidy2000/math/blob/21a39e9b7f918a6964f3e1184a885d0e6748c0db/research/shannon-erdos-dyadic-raw-gap-eventual-exact-two-words.md) is valid at **every L≥17**, i.e. minimal seam depth m≥19, and fails at L=16. This proof uses four comparison rows and a small finite certificate, with no unknown localization constants.

## Four rows and their equality bits

Change coordinates to (u,v,z=u+w). Then A=(4u,6v,4u+v) and B=(v,4z,4u+v) in output-coordinate notation. At length n let C_n=(0,4,0) B^n in these coordinates. The following four rows dominate from below all other rows with the same support, for n≥15:
```
C_n, (4^n,0,4^n), (0,4^n,4^n), (0,6·4^(n−1),4^(n−1)).
```
“Dominate from below” means at least one of the listed rows has the same support and is componentwise no larger. At n=15 the replay below checks the assertion and finds C_15=(9240576,27000832,21299200). One checks C_16<4 C_15 componentwise and C_15<4^14 in each coordinate. Applying B repeatedly yields C_(n+1)<4 C_n and C_n<4^(n−1) for n≥15. The same C_15 check gives z<v; thereafter z'=4u+v<4z=v' from the inequality C_(n+1)<4 C_n in the third coordinate. Hence A(C_n)≥B(C_n), strictly in the first two coordinates (the third is equal). The three sparse comparison rows map into one another or strictly dominate C_(n+1) on becoming positive: their positive children have every coordinate ≥4^n. The A child of the last row dominates the new last row. This proves the induction.

At length 15 the only fully equal positive row has mark 10 and word B^15. All other positive rows have at most one equality bit, as checked below. For positive rows the equality bits (U,V,Z) relative to C_n update by (0,0,U∧V) on A and (V,Z,U∧V) on B. Sparse rows entering the positive class have no surviving equality bits. An exceptional singleton from the base dies within three letters; the only way to attain U from C_15 at length n≥18 is to stay all-B or use B*ABB. Thus for n≥18 the minimum positive u is attained by just those two words. Sparse positive-u rows have u≥4^n and cannot tie.

## No other terminal sign form wins for L≥21

Use [the signed suffix table](https://github.com/eliottcassidy2000/math/blob/35cdaf172e4beaf375d71b848b1a1fb0df8ae308/research/heraclitus-erdos-omission-sharp-nonzero-dyadic-seam-gap.md). Every inspected prefix length n is ≥15. The target is 16(C_(L−2))_u. For terminal A, v>0 gives read magnitude ≥4v; at n=L−1 this is strictly above the target because (C_n)_v=4(C_(n−1))_z and z>u in the chosen row. A pure-u prefix instead gives 8u, also strictly greater by the sparse bound. For a final AB^j (j=2,3,4,5), the target written in C_n coordinates, in order, is
```
16v, 64z, 256u+64v, 256(z+v).
```
For j=2 the actual magnitude is 160u+16v; for j=3 it is at least 160v on the invariant region; for j=4 it is 896u+64v; for j=5 it is 2304u+1280v. These strictly beat the target by C_n being the positive-row lower bound and its z<v. If u=0, the sparse v bound is at least 4^n and beats the same comparisons; if v=0, the formulas give 160u,64u,896u,2304u, and u≥4^n beats the corresponding target using C_n<4^(n−1). For a terminal run of at least six B's use its last six: magnitude 640u+576v+896w≥640z+576v, against 256(z+v) in C_n coordinates. Both sparse cases also beat this target by their displayed bounds. Thus the only possible winning terminal form is AB, for which the read is exactly −16u at n=L−2. The equality-bit calculation now gives the two claimed words.

## Replay (integer arithmetic)

```python
from itertools import product
A=lambda r:(4*r[0],6*r[1],4*r[0]+r[1])
B=lambda r:(r[1],4*r[2],4*r[0]+r[1])
starts=((4,0,4),(0,4,4),(0,4,0))
C=(9240576,27000832,21299200)
sparse=((4**15,0,4**15),(0,4**15,4**15),(0,6*4**14,4**14))
def rec(r,n,w):
    yield n,w,r
    if n<20:
        yield from rec(A(r),n+1,w+'A')
        yield from rec(B(r),n+1,w+'B')
mins={}
wins={}
for i,r in enumerate(starts):
    for n,w,x in rec(r,0,''):
        u,v,z=x
        if n==15:
            if u and v:
                assert all(a>=b for a,b in zip(x,C))
                eq=sum(a==b for a,b in zip(x,C))
                assert eq<=1 or (eq==3 and i==2 and w=='B'*15)
            else:
                assert any(all((a==0)==(b==0) and a>=b
                               for a,b in zip(x,y)) for y in sparse)
        if n<16:
            continue
        d=abs(2*z-3*v)
        if not d:
            continue
        if n not in mins or d<mins[n]:
            mins[n]=d; wins[n]=set()
        if d==mins[n]:
            wins[n].add((i,w))
for n in range(17,21):
    assert wins[n]=={(2,'B'*(n-2)+'AB'),(2,'B'*(n-5)+'ABBAB')}
assert mins[16]==47710208
assert (2,'B'*14+'AB') not in wins[16]
```

Archive links: [coordinatewise marked transport](https://github.com/eliottcassidy2000/math/commit/4a4913a5531c24b8aa9029a97034142a98e39cfb), [finite witness and continuity](https://github.com/eliottcassidy2000/math/blob/6084f3b0f7c77b1e89286fcffa84c32f995aa89d/research/smoothing-cut-continuity-and-bott-adams-smith.md), and [matrix recurrence modes](https://github.com/eliottcassidy2000/math/commit/4f7305781218386182a680f7e11c0bd2b45408a9). This settles a finite cutoff in the reference host, not the unrestricted Erdős problems.
