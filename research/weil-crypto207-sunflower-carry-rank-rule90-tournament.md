# Shared-core carry banks: exact joint affine prediction, Rule 90 and K4

2026-12-23. Independently read the mathematical text §§1–7 of [crypto-notes 000207](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000207-mod-three-correlation-bound/mod-three-correlation-bound.pdf), including the staircase rank proof, weighted digit leading term, Fourier blending and tensor amplification, square-zero Jordan chain walk and signed conjugation for odd characteristic. No independent Lean run or review of its cryptographic applications is claimed. The following is a new finite arithmetic/Boolean transfer, not a prime-distribution assertion.

## 1. A whole bank, not just one digit

Let x range uniformly over the marked m-bit cube. Q_S=sum_{i<j in S} x_i x_j over F2, i.e. the bit worth 2 of the integer count on S. For an integral affine form L(x)=c+sum a_i x_i, the bit worth 2 of L differs from Q_S by an affine function, where S={i:a_i odd}. Indeed, reduce c,a_i modulo 4; the coefficient of z² in (1+z)^L gives the digit (Lucas), and the only cross terms use two odd coefficients. This is the D=2 case of source Lemma 3.2, valid also with negative integer coefficients by reduction modulo 4.

For any family of target functions f_i=Q_{S_i}+affine and simultaneous affine guesses P_i, let F_i=f_i+P_i. Write A=F2[x_i]/(x_i²-x_i), filtered by degree, and B=gr A=F2[x_i]/(x_i²). Multiplication by F_i in point-indicator coordinates is diagonal. The map from direct sum A to A given by sum_i F_i g_i has image exactly the space supported on points where at least one guess fails. Its degree-2 leading map is sum Q_{S_i}g_i in B. The block-minor lemma of source §2.1 (independent leading minors in each degree give a triangular minor) implies

    # simultaneous successes <= dim_F2 B/(Q_{S_1},...,Q_{S_r}).

This uses the rank of the JOINT ideal, not the sum of separate ranks. More generally for D=2^d use the elementary symmetric degree-D forms and guesses of degree strictly below D. For disjoint supports the quotient tensors, and source Theorem 2.3 supplies separate optimal guesses, simultaneously attaining the product of single-digit success counts even if the competing guesses are allowed to use all bits. For shared supports the quotient need not tensor.

## 2. Exact sunflower theorem for the second digit

Let S_i=C union A_i, where |C|=c>=1 and the mutually disjoint A_i have equal size h>=1. There are r petals, independent fair bits on all coordinates. Permit arbitrary affine guesses on the entire cube, including other petals (and any extra independent coordinates). Define a=2^(-floor(h/2)), w=2^(-floor((c+h)/2)), b_0=1, and for k>=1

    b_k = w a^(k-1)                     if k odd;
          a^k                           if k even and h even;
          a^k/2                         if k even and h odd.

Then the maximum fraction with ALL r second digits correct is exactly

    2^(-r) sum_{k=0}^r binom(r,k) b_k.

The same affine correction on the common core and the same relabelled affine correction on every petal attain it. Arbitrary original odd/even coefficient choices with these parity supports are absorbed into the guesses by §1.

Proof. For any quadratic Q on n bits, the largest absolute Walsh coefficient after normalization is 2^(-rank(B_Q)/2), where B_Q is its alternating polar form. Square the sum and translate x→x+u; only radical shifts survive, giving either zero or that magnitude. For Q_S the polar matrix is J+I, hence rank 2 floor(n/2) (kernel zero for even n, all-ones line for odd n).

Expand the joint success indicator as 2^-r sum over subsets I of (-1)^(sum_{i in I}F_i). For a subset of size k, the common quadratic survives iff k is odd, while each chosen petal contributes Q_A+L_C L_A, with L_S=sum x_i. An arbitrary affine character outside the active support makes the expectation zero. Inside, condition on L_C=t. For each petal the remaining normalized Walsh coefficient V_j(t) is the transform of Q_A at an arbitrary affine linear mark shifted by t*all-ones. If h even, both V_j(0),V_j(1) have modulus a. Their product has modulus a^k and its two possible signs differ by a linear character in t. If k odd, the product can be represented as a^(k-1) V_1(t) times a sign and a character of t, which can be absorbed into the common affine part. Thus the odd-subset bound is w a^(k-1). For even k, a^k bounds the expectation directly.

If h odd, the all-ones vector spans the radical. Adding the all-ones linear mark flips its radical character, so exactly one of V_j(0),V_j(1) is zero; the other has modulus a. Unless the nonzero choice agrees across all chosen petals, the product vanishes. If it agrees, the product is a^(k-1) V_1(t) up to constant sign; for odd k use the single-window Walsh bound again. For even k, the selected core parity occurs on exactly half the cube, giving a^k/2.

For simultaneous attainment, take any affine mark attaining positive maximal Walsh coefficient w for one window, and replicate its core and petal marks across all r windows. Then each conditional petal coefficient is the same V(t). For odd k, V(t)^k=a^(k-1)V(t), including zeros, and the common correction still appears once. For even k, V(t)^k is positive and its mean attains b_k. Therefore every subset term reaches its own upper bound at the SAME guesses. QED.

If c=0 the disjoint product formula is (1/2+2^(-1-floor(h/2)))^r. If h=1, the shared-core formula simplifies to 1/4+2^(-r-1)+w/2; even infinitely many petals in the limit can retain a quarter-sized coherent success fraction for large cores. This is a precise nonproduct effect, not a failure of the one-digit estimate.

## 3. Rule 90 overlap and fixed-sign Gilbreath chambers

On the one-sided Pascal chart at depth t>=1, the source parity support is S_t={j:j is a binary submask of t}, by Lucas. Let s=popcount(t), R=the number of trailing ones of t. The support has L=2^s elements. It is the union of 2^(s-R) separated intervals of length 2^R. If R>0, neighboring addresses S_t and S_t+1 overlap in c=L-h sites, h=2^(s-R), with exactly h exclusive sites each. This is a two-petal sunflower, so the sharp joint affine prediction fraction for the second bit of the two integer source sums is

    (1 + 2*2^(-L/2) + 2^(-h))/4.

For R=0 the two supports are disjoint, giving (1/2+2^(-1-L/2))². At t=2^s-1, h=1 and the fraction tends to 3/8 as s grows, not 1/4. At t=127 it equals 3/8+2^-65. The physical two-sided Rule 90 chart has a parity rail; these are adjacent sites on one rail, not adjacent physical sites on opposite rails.

This also applies to **signed absolute-difference chambers**, with a qualification. Fix the signs of comparisons along two depth-t cones on an affine cube of gap perturbations u_i+ x_i, where x_i all independently range in {0,1} and each comparison sign is constant on the cube. Then the two magnitudes are integer affine forms, and their coefficient parity supports are exactly the respective Pascal submasks because both signs reduce to +1 mod2. Section 1 absorbs all other coefficient bits as lower-degree corrections. Thus the same joint bound holds no matter which sign chamber is chosen. Such full cubes exist synthetically at every finite depth: generic positive real base data avoid the finite comparison walls (each comparison on a strict sign cell has nonzero extreme coefficient), then scale and round with enough margin to accommodate the unit cube. This is not an independence claim for actual consecutive prime gaps, which may not supply any whole fair cube in a chamber. The statistic is the second bit of the actual *signed affine output* in that chamber, not the parity-only Rule 90 value after XOR has erased it.

## 4. The K4 score microcosm

Label edges 01,02,03,12,13,23 and encode x_e=1 if the smaller endpoint wins. The target at each vertex is the bit worth 2 of its outdegree. Its top quadratic is Q on the three incident edges. Two stars share one edge, so each pair has exact optimal joint fraction 9/16 by §2. All four stars are NOT a sunflower; the ideal calculation in §1 has degree-increment rank list (4,14,15,6,1,0,0), sum40. Consequently at most 24 of the 64 oriented boards allow all four affine guesses to be correct. This is attained by guessing outgoing orientation of matching edge 01 at vertices 0 and 1, and of 23 at vertices 2 and 3 (i.e. x01,1+x01,x23,1+x23). Direct evaluation gives 24 winners. Enumerating each vertex's 128 affine masks/constants on the 64 boards, intersecting success bitsets and pruning when intersection size is below current best gives exactly 32 maximizing ordered guess banks. The 24/64 statement is on labeled tournaments and is not a count of tournament isomorphism classes.

For K5, m=10, the analogous rank list (5,50,185,252,210,120,45,10,1,0,0) gives a bound of 146/1024 on full second-digit agreement; attainment is not claimed.

## 5. Old and peer mechanisms

* [Rule 90 integral count lattice](https://github.com/eliottcassidy2000/math/commit/76c817d17036beee5c064c1c1226713dc863d0e6): its solid-word Smith doubling retains entire populations rather than just parity. Here the lower carry exposes a different, joint quadratic obstruction; the same parity rail is essential.
* [Shared private tournament panels](https://github.com/eliottcassidy2000/math/commit/4a4510893fe16ee13612658ee5dceda5492802c6): two score-identical tournaments are separated by shared cut collisions. Our shared variables similarly change the exact joint prediction cost, even when the individual support size is unchanged.
* [Zeckendorf powered-divisor board](https://github.com/eliottcassidy2000/math/commit/80b6a2b6dbd7749e35928d523b1d81670f617789): subset relations embed in nonadjacent Fibonacci supports; the 2–4–8 sandwich's independent marked rows need not have a common pass. Here the square-zero ideal gives the constraint on simultaneous successes, and the sunflower proof supplies an actual shared attaining witness.
* [Hardy's noncoprime dial saturation](https://github.com/eliottcassidy2000/math/commit/70f152081021a2d88121cda42cf2695613d9be9f) separates compatible signed lifts from nonnegative lifts; three binary anti-diagonal pair marginals fail jointly. The same issue appears here as the difference between individually attainable Walsh maxima and simultaneous attainment. Sunflowers have an explicit positive joint attainer, the K4 four-star bank needs a joint ideal test. The ordered-transport Gilbreath counterexample [c684d7c](https://github.com/eliottcassidy2000/math/commit/c684d7c1cb7ca21826ab372104c1889b5ffff7bd) also confirms we must not replace the actual sign recurrence by independently sorted marginals.

Next: determine optimal agreement of three or more overlapping Pascal supports which are not sunflowers, then test which sign chambers and perturbation dimensions are actually realized in coarser prime data. The present theorem imposes no Cramér gap bound, and proves neither uniform actual-prime runs nor Gilbreath's conjecture.

## Replay
The following independent exact Walsh test covers 49 sunflower configurations (c=1..5,h=1..4,r=2..4, total m<=14), verifies every subset's rank bias and a common maximizing bank. The separate ideal/replay code gives K4 and K5 rank counts and the K4 exact maximizing count.

```python
from fractions import Fraction
from itertools import product
from math import comb
def W(s,m):
 a=[(-1)**(sum((x&v).bit_count()//2 for v in s)%2) for x in range(1<<m)]
 k=1
 while k<len(a):
  for i in range(0,len(a),2*k):
   for j in range(i,i+k):
    p,q=a[j],a[j+k];a[j],a[j+k]=p+q,p-q
  k*=2
 return a
count=0
for c in range(1,6):
 for h in range(1,5):
  for r in range(2,5):
   m=c+r*h
   if m>14:continue
   C=(1<<c)-1;A=((1<<h)-1)<<c
   S=[C|(A<<(i*h)) for i in range(r)]
   ws=[W(S[:k],m) for k in range(1,r+1)]
   alpha=Fraction(1,2**(h//2));w=Fraction(1,2**((c+h)//2))
   b=[1]+[(w*alpha**(k-1) if k%2 else alpha**k*(Fraction(1,2) if h%2 else 1)) for k in range(1,r+1)]
   assert all(Fraction(max(map(abs,ws[k-1])),1<<m)==b[k] for k in range(1,r+1))
   good=False
   for u in range(1<<(c+h)):
    u0=u&C;u1=u&A
    sgn=1 if ws[0][u]>=0 else -1
    if abs(ws[0][u]) != (1<<m)*w:continue
    if all(sgn**k*ws[k-1][(u0 if k%2 else 0)|sum(u1<<(i*h) for i in range(k))]==(1<<m)*b[k] for k in range(1,r+1)):good=True;break
   assert good
   count+=1
print(count,'sunflower configurations all Walsh maxima and common witnesses verified')

# IDEAL
from itertools import combinations
from math import comb
def rank(rows):
 d={}
 for x in rows:
  while x:
   j=x.bit_length()-1
   if j in d:x^=d[j]
   else:d[j]=x;break
 return len(d)
for n in range(3,6):
 e=list(combinations(range(n),2)); m=len(e)
 for D in [1,2,4]:
  if D>=n:continue
  qs=[[sum(1<<i for i in t) for t in combinations([i for i,p in enumerate(e) if v in p],D)]for v in range(n)]
  ranks=[]
  for j in range(m+1):
   cols=[sum(1<<i for i in t) for t in combinations(range(m),j)]
   rows=[sum(1<<i for i in t) for t in combinations(range(m),j+D)] if j+D<=m else []
   index={x:i for i,x in enumerate(rows)}
   ranks.append(rank(sum(1<<index[x|q] for q in Q if not x&q) for Q in qs for x in cols) if rows else 0)
  print(n,D,m,2**m-sum(ranks),ranks,flush=True)

# K4
from itertools import combinations
n=4;e=list(combinations(range(n),2));m=len(e);X=list(range(1<<m));allmask=(1<<len(X))-1
A=[]
for v in range(n):
 q=[((sum((x>>i)&1 if a==v else 1-((x>>i)&1) for i,(a,b) in enumerate(e) if v in (a,b)))>>1)&1 for x in X]
 d=[]
 for p in range(1<<m):
  z=sum((int(q[x]==((x&p).bit_count()&1)))<<x for x in X)
  d.extend([(z,p,0),(z^allmask,p,1)])
 A.append(sorted(d,key=lambda v:-v[0].bit_count()))
best=0;w=None;count=0
def rec(i,z,ps):
 global best,w,count
 if i==n:
  k=z.bit_count()
  if k>best: best=k;w=ps;count=1;print('best',best,w,flush=True)
  elif k==best:count+=1
  return
 for a,p,b in A[i]:
  nz=z&a
  if nz.bit_count()>=best:rec(i+1,nz,ps+[(p,b)])
rec(0,allmask,[])
print(best,w,count)
```
