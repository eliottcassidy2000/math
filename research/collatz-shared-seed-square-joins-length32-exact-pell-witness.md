# Exact shared-seed square joins first occur at shortcut horizon 32

There is an actual seed with both early raw-square joins, not just a pair of compatible residue classes. Both fresh rivals take exactly **32 shortcuts**. Together with the [length-31 exclusion](https://github.com/eliottcassidy2000/math/blob/d08dbd6ab63211b8df7c9b7954a773ba194336c9/research/collatz-shared-seed-square-joins-length31-norm-exclusion.md), this makes **32 the exact least common horizon** in the studied family k≥7, m≡1 mod 8. The witness is an integer specified by an exact Pell power rather than expanded in decimal.

## Exact certificate

Set
```
p  = 14755320499
E  = 5534265760547432
H  = 30944149893021696
C  = 28363034976
D  = 42544552459
W0 = 13404763112
Q  = 13947137604
X + Y√6 = (6−√6)(5+2√6)^E
x = X/3
u = (x²−C)/(2p)
W = W0 + Q u
n = W−5
```

The same certificate works with E replaced by E+tH for every nonnegative integer t. The norm is X²−6Y²=30, so 3x²−2Y²=10 and 3C−2D=10. Hence **x²=2pu+C and Y²=3pu+D** on the same u. In particular the raw square tests are not satisfied at independently chosen seeds.

Multiplication by 5+2√6 preserves 3|X. Exact modular powering gives x≡12894582897 and Y≡14723678896 (mod p), so p|x²−C. It also gives x²−C even and u≡2053030 (mod 2²²), hence W≡2²¹ (mod 2²⁴). Thus W=8⁷m with m≡1 (mod 8). The displayed repeat step preserves the modular pair used in both congruence checks. Six exact Pell iterations already give x²>C+2p, and the positive coordinates then increase, so u>1.

## The actual routes

At landing j use the following inverse word, where 0 maps y to 2y and 1 maps y to (2y−1)/3:
```
j=1, y₁=3W/2−7:  00100011011011011111111111001011
j=2, y₂=9W/4−10: 00001011111111101111111100001011
```
Along W=W0+Qu every intermediate inverse label is an integral affine function of u. This is checked at coefficient level in the replay; an integral odd inverse is automatically odd. The resulting starts are
```
z₁ = 8589934592 u + 8255890315
z₂ = 12884901888 u + 12383835467.
```
Both are positive and smaller than n for u≥1. Adding the actual landings gives exactly 2pu+C and 3pu+D. Both routes arrive on the even edge while the marked seed arrives on the odd edge. The replay also checks that no earlier rival vertex equals a seed-prefix vertex (including any premature visit to the target) for u≥1. Thus both are actual first meetings with the corresponding seed prefix. It is unnecessary to evaluate the huge Pell integer or to assume that two residues lift independently.

Why this pair: its two tapes have identical lengths and counts of odd inverses, so they share the same large numerator p=2³²+3²¹. After canceling p from the joint equation the slopes have ratio 2:3 and the norm collapses to the small discriminant 6, instead of a generic pair of large slopes. This uses the [joint norm setup](https://github.com/eliottcassidy2000/math/blob/4ff009760985a35a2d2fb0b63c054d0370088ecf/research/collatz-simultaneous-raw-square-joins-pell-test.md) and the distinction between separate and joint square filters. It is not a universal Collatz descent result.

## Replay

```python
from fractions import Fraction as F
P=14755320499; C=28363034976;D=42544552459
W0=13404763112;Q=13947137604;E=5534265760547432
words=['00100011011011011111111111001011','00001011111111101111111100001011']
def mul(a,b,m):return ((a[0]*b[0]+6*a[1]*b[1])%m,(a[0]*b[1]+a[1]*b[0])%m)
def pair(e,m):
 a=(5,2);r=(6,-1)
 while e:
  if e&1:r=mul(r,a,m)
  a=mul(a,a,m);e//=2
 return r
# x=X/3, y=Y; use the factor 3 before division.
M=2**23
X,_=pair(E,3*M);assert X%3==0
t0=((X//3)**2-C)%(2**23)
assert t0%2==0
u=(t0//2)*pow(P,-1,2**22)%2**22
assert (W0+Q*u)%2**24==2**21
X,Y=pair(E,3*P)
assert X%3==0 and (X//3)**2%P==C%P and Y*Y%P==D%P
print('residues', X//3%P,Y%P,u,(W0+Q*u)%2**24)
# On W=W0+Q*u, verify every affine inverse is integral.
S=(Q,W0-5); Y1=(3*Q//2,3*W0//2-7);Y2=(9*Q//4,9*W0//4-10)
for w,t,y in zip(words,[1,2],[Y1,Y2]):
 a,b=map(F,y);trace=[y]
 for bit in w:
  if bit=='1':a,b=2*a/3,(2*b-1)/3
  else:a,b=2*a,2*b
  assert a.denominator==b.denominator==1
  trace.append((a,b))
 assert 0<a<S[0] and a+b<S[0]+S[1] and b>0
 assert (a+y[0],b+y[1])==((2*P,C) if t==1 else (3*P,D))
 # After u=1, each pair of unequal-slope lines can cross at most once.
 # Largest nonnegative crossing parameter with any prior seed vertex or target.
 crossings=[]
 for p in trace[1:]:
  for q in [S,Y1] if t==1 else [S,Y1,Y2]:
   assert p!=q
   if p[0]!=q[0]:crossings.append((q[1]-p[1])/(p[0]-q[0]))
 print('rival',t,(int(a),int(b)),'max-crossing',max(crossings))
 assert all(v<1 for v in crossings)
# First six exact Pell iterates suffice to bound all later ones below.
x,y=2,-1
for _ in range(6): x,y=5*x+4*y,6*x+5*y
assert x>0 and y>0 and x*x>C+2*P and E>=6
# Prove the displayed arithmetic progression of exponents, not just one e.
H=30944149893021696
assert mul(pair(E+H,3*M), (1,0),3*M)==pair(E,3*M)
assert pair(E+H,3*P)==pair(E,3*P)

```
