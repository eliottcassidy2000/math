# Binary-decimal square quotients: root bound 10^16

Extends [the trillion-root theorem](https://github.com/eliottcassidy2000/math/commit/47cdc90050f267ad6d5d9b7f9bd224fb7d883e56). **Finite-exact:** if positive decimal 0/1 integers A,B satisfy B=n²A for n≤10^16, then n is a power of ten. There is no restriction on lengths of A,B. The all-root conjecture remains open.

The acceleration is a suffix-rank sieve built INSIDE the real mantissa recursion, complementing [Neményi's full quotient census](https://github.com/eliottcassidy2000/math/commit/7c508d5a6f10da818317c5cf5939799125469186). Strip trailing decade factors. Both integers may then be assumed to end in 1. For n modulo 10^s, let m=n² mod10^s. A necessary and sufficient test for two binary units modulo 10^s with mA=B is to begin with carry (m−1)/10 (m must end in 1), then at each further digit try u=0,1, retaining (c+mu)//10 when (c+mu) mod10≤1. This is literal right-to-left multiplication, and lifting need only extend the surviving root residues. At depths 1–10 the counts are 2,4,8,24,88,360,1400,5496,21192,84648.

Let S be sorted surviving root residues at modulus 10^10. Exact rank(X)=floor(X/10^10)|S|+#{s∈S:s≤X mod10^10}. Use rank(hi)−rank(lo−1) on each paired mantissa cell from the earlier proof. If zero discard; if ≤8 enumerate the roots by inverse rank; otherwise subdivide the two prefixes. This combines real and p-adic restrictions before the expensive graph search.

For 10^12<n≤10^14, 55,183 distinct roots survive the mantissa/10-digit suffix filter, 233 pass the 16-digit suffix, and all fail exact backward reachability (max 5291 states). For 10^14<n≤10^16, 824,191 survive the combined filter, 87 pass the 20-digit suffix, all fail exact backward reachability (max 5115 states). No cutoff reached. Counts in the upper range by normalization L=28,29,30,31,32 are 19115,76038,148325,294916,285797; long suffix survivors 0,4,13,43,27.

Exact replay:
```python
from math import isqrt
from bisect import bisect_right

def suffix(n,s):
    m=n*n%10**s
    if m%10!=1:return False
    C={(m-1)//10}
    for _ in range(1,s):
        C={t//10 for c in C for u in (0,1)
           if (t:=c+m*u)%10<=1}
        if not C:return False
    return True

S=[1,9]
for s in range(2,11):
    S=sorted(r+j*10**(s-1) for r in S for j in range(10)
             if suffix(r+j*10**(s-1),s))
assert len(S)==84648
R=10**10; N=len(S)
def rank(x):
    if x<0:return 0
    q,r=divmod(x,R)
    return q*N+bisect_right(S,r)
def value(k):
    q,r=divmod(k,N)
    return q*R+S[r]

def reverse(m):
    hi=m//9; c=(m-1)//10
    assert m%10==1 and 0<c<=hi
    seen={c}; todo=[c]
    for s in todo:
        for u in (0,1):
            for v in (0,1):
                t=s+m*u-v
                if t%10:continue
                t//=10
                if not 0<=t<=hi:continue
                if t==0:return True,len(seen)
                if t not in seen:seen.add(t);todo.append(t)
    return False,len(seen)

def certify(low,high,L0,L1,d):
    seen=set(); post=0; states=0
    for L in range(L0,L1+1):
        scale=10**L; todo=[(1,1)]
        while todo:
            p,q=todo.pop()
            a=(scale*9*q+9*p)//(9*p+1)
            b=scale*(9*q+1)//(9*p)
            if a>b:continue
            lo=isqrt(a); lo+=lo*lo<a
            lo=max(low,lo);hi=min(high,isqrt(b))
            if lo>hi:continue
            i,j=rank(lo-1),rank(hi)
            if i==j:continue
            if j-i<=8:
                for k in range(i,j):
                    n=value(k)
                    if n in seen:continue
                    seen.add(n)
                    if not suffix(n,d):continue
                    post+=1
                    found,t=reverse(n*n)
                    assert not found
                    states=max(states,t)
            else:
                todo.extend((10*p+u,10*q+v) for u in (0,1) for v in (0,1))
    return len(seen),post,states

assert certify(10**12+1,10**14,24,28,16)==(55183,233,5291)
assert certify(10**14+1,10**16,28,32,20)==(824191,87,5115)
```

Three historical routes: [signed ninth-power meet-in-the-middle verifier](https://github.com/eliottcassidy2000/math/commit/49f4977f0de82c313e872ea681ecebcbe1c09e1a) indexes exact sorted arithmetic keys; [shifted Fermat short CRT intervals](https://github.com/eliottcassidy2000/math/commit/ad5a75b24125d379633c2f393be462634d03b1f9) counts actual permitted positions rather than a mean density; [7417 trace clock and palindrome residue automaton](https://github.com/eliottcassidy2000/math/commit/02f6f85a191f131ff35eb4ac057eb15b47e61e7c) retains marked states rather than merely the quotient count.

For nondecade n≤10^16 this excludes eventual 6/7 tails of n²x whenever x itself has an eventual 6/7 tail with unbounded 6-runs and infinitely many 7s. This includes actual prime-half-gap parity by Shiu, not π without a further proof.
