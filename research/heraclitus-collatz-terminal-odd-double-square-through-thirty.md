# Terminal-odd Collatz square-shift and square rival: exclusion through 30 inverses

This answers the extension of the [mixed-arm bank](https://github.com/eliottcassidy2000/math/blob/63cb06c198ca178990bfc0a10e900feb544594e5/research/collatz-terminal-odd-double-square-mixed-arm-exclusion.md) that excluded length ≤16. For every **even initial odd-run length k≤100**, every seed with n+1 square, and every terminal odd cooling landing still at or above n, **no fresh rival below n that is itself a square reaches the landing within 30 shortcuts**. This uses the original shifted seed and square rival; it does not require a square chord. The independent [fixed-14-halving limit of 50](https://github.com/eliottcassidy2000/math/blob/4b4ab6dbb4ab9811d7cd9442840c13fc5cc4040c/research/collatz-terminal-fourteen-shift-square-rival-exclusion-through-fifty.md) is stronger at that index alone.

## Reverse compiler

Write n=2^k v²−1, v odd, with y=(3^k v²−1)/2^t the terminal odd landing. Since 3^k v² is an odd square t≥3. For t odd, y≡1 mod 3, so the only predecessor is 2y, already used. For even t≥k, y<n for any positive v because 3^k/2^t≤(3/2)^k<2^k (k≥2) and the integer factor gap dominates the intercept. Thus only even 4≤t<k need testing. Freshness forces the initial reverse move to be odd.

After i inverse moves with o odd moves, write the candidate as z=(2^i y−c)/3^o. One even inverse updates c to 2c; one odd inverse updates c to 2c+3^o. The prefix matches the original seed only if 3^min(k,o) divides 2^i+2^t c. To prune by height with h moves left, let O(z)=(2z−1)/3. For positive vertices both true inverse maps are increasing and are at least O, so every remaining completion of length at most h is bounded below by O^h(z)=(2/3)^h(z+1)−1. In the proof it suffices to compare this affine expression in v² with n at v²=1 and compare slopes; if both differences are nonnegative, nobody in that prefix can be smaller. If a relaxed bound becomes negative, it gives no rejection. This is a whole-lift affine bound rather than a bound based on one representative seed.

At a candidate ending at rival square w², oddness of the terminal y forces w²≡(2^i−c)·(3^o)^(−1) mod 2^(i+1). This is tested on the candidate word, not inferred just from its first letter. Then the exact equation is

    (3^k · 2^max(i−t,0)) v² − (3^o · 2^max(t−i,0)) w²
        = 2^max(i−t,0) + c · 2^max(t−i,0).

Track its valuation at 3 and residue tests without mixing square parameters from other words. The reverse search reaches 24,695 states after prefix pruning. There are 71 height- and 3-adic-eligible endpoints; 8 pass the square residue required by the odd terminal address. Four die at 49, 121, 3481 and 29929. The remaining reduced norm equations are:

| (k,t,i) | Equation | Exact rejection |
|---|---|---|
| (12,6,30) | (4096v)² − (81w)² = 12983 | Divisor pairs give no half-sum divisible by 4096 |
| (14,8,28) | (1024v)² − (9w)² = 263 | Divisor pairs give no half-sum divisible by 1024 |
| (14,8,29) | (2048v)² − 6(9w)² = 1322 | 6 is nonsquare mod 661 and the right side has valuation one there |
| (14,8,30) | (2048v)² − (27w)² = 1727 | Divisor pairs give no half-sum divisible by 2048 |

For the split cases, v>0 and N>0 guarantee that both signed factors are positive; it suffices to test the half-sum. For the nonsplit case, mod 661 both coefficients must vanish, contradicting the norm mod 661². This explains why the strongest four failures need not come from a modest residue bank. No bounded sample of v is used.

## Exact replay (Python)

```python
from math import gcd, isqrt
from collections import Counter
import json
D=30; K=100
p3=[3**i for i in range(K+D+1)]
st=[(m,{x*x%m for x in range(m)},{x*x%m for x in range(1,m,2)}) for m in [64,81,125,49,11,169,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,197,1021,121,3481,29929]]
C=Counter()
surv=[]
for k in range(2,K+1,2):
 E=1<<k;A=p3[k]
 for t in range(4,k,2):
  T=1<<t
  if A<T*E and A-T*E+T-1<0: continue
  def rec(i,o,c,w):
   Q=1<<i;F=p3[o]
   if (Q+T*c)%p3[min(k,o)]:return
   h=D-i
   # Relax every remaining edge to an odd inverse.
   M=1<<h;Fh=p3[h]
   sl=M*Q*A-F*Fh*T*E
   it=F*Fh*T-M*Q-T*(M*c+F*(Fh-M))
   if sl>=0 and sl+it>=0:return
   C['visited']+=1
   sl=Q*A-F*T*E; it=F*T-Q-T*c
   if sl<0 or sl+it<0:
    l=1<<max(0,i-t);r=1<<max(0,t-i);N=l+c*r;g=A*l;b=F*r
    nn=N;vv=0
    while nn%3==0:nn//=3;vv+=1
    if not(vv<k and (vv<o or (vv-o)%2 or nn*r%3!=2)):
     C['ternary']+=1
     residue=((Q-c)*pow(F,-1,2*Q))%(2*Q)
     if residue:
      v2=(residue&-residue).bit_length()-1
      if v2%2 or (residue>>v2)%min(8,(2*Q)>>v2)!=1: residue=-1
     if residue>=0:C['odd_terminal_square']+=1; print('shortlist',k,t,i,w,flush=True)
     good=True
     for m,S,Sodd in st:
      G=g%m; B=b%m; Z=N%m
      # Cache image of G times all allowed squares.
      key=(m,G)
      X=cache.get(key)
      if X is None:
       X={G*v%m for v in (Sodd if m==64 else S)}
       cache[key]=X
      if not any((B*z+Z)%m in X for z in S):
       good=False
       if residue>=0:print('veto',m,flush=True)
       break
     if good and residue>=0:surv.append([k,t,i,o,c,w,g,b,N])
   if i<D:
    rec(i+1,o,2*c,w+'0')
    rec(i+1,o+1,2*c+F,w+'1')
  cache={}
  rec(1,1,1,'1')
print(C,len(surv),flush=True)
assert [(k,t,i) for k,t,i,*_ in sorted(surv)] == [(12,6,30),(14,8,28),(14,8,29),(14,8,30)]
for k,t,i,o,c,w,g,b,N in surv:
 d=gcd(g,b); g//=d; b//=d; N//=d
 a,e=isqrt(g),isqrt(b)
 if a*a==g and e*e==b:
  for u in range(1,isqrt(N)+1):
   if N%u:continue
   v=N//u
   assert (u+v)%(2*a)!=0
 else:
  assert (g,b,N)==(2097152,243,661)
  p=661
  assert all(p%j for j in range(2,isqrt(p)+1))
  assert pow(6,(p-1)//2,p)==p-1
  assert (2*N)%p==0 and (2*N)%(p*p)!=0
print('No terminal-odd square rivals up to length 30 on even k≤100.')
```
