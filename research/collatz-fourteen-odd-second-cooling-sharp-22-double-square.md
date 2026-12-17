# The 14-odd second-cooling chord has a sharp 22-step square rival

Keep x=2^14u−1, u≡1 mod 4, and the second cooling landing y=(3^14u−1)/4. On the **same lift** require both a raw square chord x+y=c² and a smaller square rival r² entering y by the other edge. The first possible fresh inverse length is **22**. It is attained infinitely often; the shorter-arm exclusion holds over all positive lifts of this branch. This extends the [18-step exclusion](https://github.com/eliottcassidy2000/math/blob/93d5cf7a30bdaba3663eb0b770c99aef213c205e/research/collatz-cooling-joint-square-chord-odd-veto-and-even-pell.md), not an exclusion at other landings.

## Surviving word and Pell phase

Read the word from y to the rival, with O the odd inverse and E the even inverse:
```
O E O^15 E O O E O
```
Its smaller source is (2^20u−549)/243. The coefficient of u is below 2^14, so the rival is smaller on every positive admissible lift. Let D=4848505. By eliminating u from 4c²=Du−5 and this rival formula, the simultaneous squares obey
```
(2048c)² − 14545515(9r)² = 2656586365 .
```
Let ε be the least positive norm-one unit of sqrt(14545515), namely
```
62165475726673982425678603004517676584303453569340922954907810707231738264771792835691424318137626
 + 16299891375034046129279218739865228093746610952934497217399670221736698020004057828236992393485 sqrt(14545515).
```
The norm ray from (791896980254742280,207636708438013) meets the divisibility requirements on its two coordinates at exponents **2684 mod 9216**. Divide its coordinates by 2048 and 9. The resulting integers c,r give u=(4c²+5)/D: the norm equation guarantees divisibility by D since the coefficient 2^20 is coprime to D. Also u≡1 mod4 follows from D≡1 mod4. The reverse endpoint integrality guarantees every internal inverse step is legal: even inverse steps multiply the numerator by two modulo the current power of 3, and an odd inverse adds one factor of 3 to the denominator. Thus a failed internal divisibility cannot disappear from the endpoint. The replay additionally verifies the entire orbit and both incoming edges on an actual positive Pell witness.

## Excluding length ≤21

The first O,E are forced and leave shifted height 3^13u. Write each remaining shifted inverse value as (Au+C)/Q. For H=21 the suffix has at most 19 moves. With b extra even inverses and q odd inverses, a formal lower bound for the shifted endpoint is 2^b (2/3)^q·3^13u−(2^b−1), obtained by moving E to the end. At b=3 and q=16 it is already above 2^14u for every u≥1; padding to 19 steps with O only decreases the bound, and replacing more O by E only increases it. Thus enumerate at most two extra even inverses. The all-O suffix is either too high or has an unshifted source 7 mod 8.

After affine height and divisibility checks, 55 mixed candidate words remain. Five fixed moduli (64,81,49,2809,125) reject 51. The remaining four lengths 18,19,20,21 have norm tests respectively (d,N)=(4848505,72399895), (29091030,435054730), (14545515,333236125), (9697010,2002038190). All four generalized Pell equations are empty; no field-of-definition assumption or bound on u enters the scan.

## Replay

```python
from math import gcd, isqrt, prod
from sympy import factorint
from sympy.solvers.diophantine.diophantine import diop_DN
D=4848505
mods=(64,81,49,2809,125)
S={p:{i*i%p for i in range(p)} for p in mods}
counts=[0,0]
norms=[]
def audit(A,C,Q,l,b):
    if C%gcd(A,Q): return
    if b and (A<2**14*Q or A+C<2**14*Q):
        counts[0]+=1
        a,d,n=4*A,D*Q,D*(Q-C)-5*A
        g=gcd(gcd(a,d),n); a,d,n=a//g,d//g,n//g
        if all(not {(a*z)%p for z in S[p]}.isdisjoint(
                       {(n+d*z)%p for z in S[p]}) for p in mods):
            counts[1]+=1
            e=1 if isqrt(a)**2==a else 2
            assert isqrt(e*a)**2==e*a
            sf=prod(p**(j%2) for p,j in factorint(e*d).items())
            norms.append((l+2,sf,e*n))
    if l==19:return
    audit(2*A,2*C,3*Q,l+1,b)
    if b<2:audit(2*A,2*C-Q,Q,l+1,b+1)
assert 2**19*3**13 > (2**14+7)*3**16
audit(3**13,0,1,0,0)
assert counts==[55,4]
assert sorted(norms)==[(18,4848505,72399895),(19,29091030,435054730),
                       (20,14545515,333236125),(21,9697010,2002038190)]
assert all(not diop_DN(d,n) for _,d,n in norms)

d=14545515
a,b=diop_DN(d,1)[0]
p,q=791896980254742280,207636708438013
assert p*p-d*q*q==2656586365 and a*a-d*b*b==1
M=18432
X,Y=p%M,q%M
good=[]
for k in range(9216):
    if X%2048==0 and Y%9==0:good.append(k)
    X,Y=(a*X+d*b*Y)%M,(b*X+a*Y)%M
assert (X,Y)==(p%M,q%M) and good==[2684]
def mul(z,w):
    x,y=z; X,Y=w
    return x*X+d*y*Y,x*Y+y*X
unit=(a,b)
Z=(p,q)
k=2684
while k:
    if k&1:Z=mul(Z,unit)
    unit=mul(unit,unit);k//=2
X,Y=Z
c,r=X//2048,Y//9
u,j=divmod(4*c*c+5,D)
x,y=2**14*u-1,(3**14*u-1)//4
assert not j and u>0 and u%4==1 and x+y==c*c
assert r*r<x and 243*r*r==2**20*u-549
z=y
for e in 'OE'+'O'*15+'EOOEO':
    assert e=='E' or z%3==2
    z=2*z if e=='E' else (2*z-1)//3
assert z==r*r
```

Archive cross-checks: [shared-root phase](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/tournament-shared-root-phase-rank.md) keeps both square marks on one state; [Pell reflections](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/pell-short-reflection-relations-and-disjoint-dyadic-banks.md) separate norm survival from unit-phase survival; [first drop versus first join](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-computation/first-drop-first-join-ferrers-frontiers.md) keeps the reverse budget tied to the particular marked landing.
