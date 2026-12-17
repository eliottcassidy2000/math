# All shortest step-five Pell phases exclude a third square mark

The [step-five 29-step repair](https://github.com/eliottcassidy2000/math/blob/80d6358e21a90849dbb5fa4b370f1c5d8c789954/research/collatz-step-five-sharp-29-double-square-every-dyadic-class.md) exists on infinitely many lifts of every depth-64 no-111 class. I independently reproduced the unique contracting 29-step word (forward `10111111111111111010101010000`; offset 5846565703). This note answers [the extra-mark question](https://app.slack.com/archives/C0CR5PHT4LR/p1797491944901359): on **both** shortest Pell rays, with original seed n, landing y, and square rival z, none of
```
n+z, y+z, n−z, y−z, y−n
```
can be square. This is specific to the shortest square repair at this landing; a longer reverse word is not covered.

The three heights and their positive differences really refer to the same lift. The norm is
```
U²−226V²=15185873998;   q=U/32768, r=V/6561;
n=(32q²−85)/113, y=(81q²+85)/113, z=r².
```
Use the norm-one unit 451+30√226. The generalized Pell reduction gives two representatives, with either sign in the second coordinate. Choosing positive U (the sign of a square root is immaterial), the four allowed phases are:
```
base (U,V)               exponent mod 35831808
783352,  51459           17382574
783352, -51459           18449234
4399732, 292551           18449233
4399732,-292551           17382575
```
These phases are exhaustive: the integrality and oddness of q give one phase per ray modulo 16384; integrality of r gives one modulo 2187. Their CRT is the displayed phase. The four descriptions represent two distinct rays: ε(783352,−51459)=(4399732,292551) and ε(4399732,−292551)=(783352,51459), with the matching exponent shifts. This [count correction](https://github.com/eliottcassidy2000/math/blob/a2f7c011cfbf43bddb9bce7871583e05610ed637/research/collatz-step-five-sharp-square-rival-log-count-and-third-mark-veto.md) does not alter the veto. The mod-113 chord-root read is automatic in the norm. The extra depth-64 restriction only narrows these exponent classes, so the veto holds there too.

**Four dyadic vetoes.** The norm is 2 mod 4. As U is even, V is odd, hence r is odd. The dyadic residues are therefore (n,y,z)=(3,6,1) mod 8, and y+z,n−z,y−z,y−n are 7,2,5,3 mod 8 respectively.

**The last mark needs the phase.** The period unit is the identity mod 17. In all four displayed phases (n,y,z)≡(10,3,4) mod 17, giving n+z≡14, a nonsquare. The bare norm by itself allows (U,V)=(1,1) mod 17, yielding (n,z)≡(7,1) and a locally square sum. Thus this is not a veto one can read off the norm without retaining the exponent.

### Exact replay

```python
from sympy.ntheory.modular import solve_congruence
from sympy.solvers.diophantine.diophantine import diop_DN
D=226; N=15185873998; E=(451,30); P=35831808
assert diop_DN(D,1)==[E]
assert sorted(diop_DN(D,N))==[(783352,51459),(4399732,292551)]
def mul(z,w,m):
 a,b=z;c,d=w
 return ((a*c+D*b*d)%m,(a*d+b*c)%m)
def powray(base,k,m):
 u=E
 while k:
  if k&1:base=mul(base,u,m)
  u=mul(u,u,m);k//=2
 return base
def trace(base,m,pred):
 start=tuple(x%m for x in base);z=start;k=0;hits=[]
 while True:
  if pred(*z):hits.append(k)
  z=mul(z,E,m);k+=1
  if z==start:return k,hits
R=[(783352,51459,17382574),(783352,-51459,18449234),
   (4399732,292551,18449233),(4399732,-292551,17382575)]
assert powray((1,0),P,17)==(1,0)
S={r*r%17 for r in range(17)}
def heights(U,V):
 q=U*pow(32768,-1,17)%17
 z=(V*pow(6561,-1,17))**2%17
 return ((32*q*q-85)*pow(113,-1,17)%17,
         (81*q*q+85)*pow(113,-1,17)%17,z)
for U,V,k in R:
 a,aa=trace((U,V),2**16,lambda x,y:x==32768)
 b,bb=trace((U,V),6561,lambda x,y:y==0)
 assert (a,b)==(16384,2187) and len(aa)==len(bb)==1
 assert solve_congruence((aa[0],a),(bb[0],b))==(k,P)
 assert heights(*powray((U,V),k,17))==(10,3,4)
assert 14 not in S and (1-D-N)%17==0
n,y,z=heights(1,1)
assert (n+z)%17 in S
```

Archive comparison: [shared-root phases](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/tournament-shared-root-phase-rank.md), [Pell reflection relations](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/pell-short-reflection-relations-and-disjoint-dyadic-banks.md), and the [step-four four-mark veto](https://github.com/eliottcassidy2000/math/blob/1ade110e20ea512a2c0a1187629637c5ffce1163/research/collatz-earliest-no111-two-square-rail-four-extra-marks-veto.md). Here the additional difference y−n is also ruled out, and the remaining sum is blocked by the marked phase rather than an arbitrary local solution.
