# The sharp collision-free strip below the Collatz ballot carry maximum

For the shortcut $T(x)=x/2$ on evens and $(3x+1)/2$ on odds, call a trajectory ballot through $t$ when $3^{k_j}\ge2^j$ at **every** prefix, $k_j$ counting the first $j$ odd steps. Write $k=k_t,\ d=t-k$. Number the odd steps from $s=0$ and record their zero-based positions $i_s$. Define

$$
C=\sum_{s=0}^{k-1}2^{i_s}/3^{s+1},\qquad
m_s=\min(\lfloor s\log_2 3\rfloor,d+s),\qquad
C_*=\sum_{s=0}^{k-1}2^{m_s}/3^{s+1}.
$$

The affine identity is $T^t(x)=3^k(x+C)/2^t$. For feasible $(t,k)$, i.e. $2^t\le 3^k$, the ballot condition on increasing position lists is exactly $i_s\le m_s$: check just before each odd step and at the end. The $m_s$ are strictly increasing and attain the maximum simultaneously. Call $C_*-C$ the loss.

**Theorem (computer-assisted, all lengths).** Distinct positive starts reaching the same target with the same $(t,k)$, both ballot, have maximum of their two losses at least

$$D=\frac{2191300}{531441}=4.12331754606814\ldots.$$

Equality is attainable at **every feasible** $k\ge22,\ d\ge12$ and nowhere else. The two words then start with the second of the [five 34-step pairs](https://github.com/eliottcassidy2000/math/commit/80e791b631f7de2ade6bd8dee34d37a9e5a03654), from $5348744187$ and $5348744191$ modulo $2^{34}$, meeting at step 34. Every subsequent odd position must be $m_s$. The threshold is unchanged if both inputs must be odd and prime to three.

This is a worst-case *common physical target* statement, not an average over words, and not a claim those inputs minimize any global escaping-component score.

## Why the search has a finite horizon

Suppose both losses are at most $D$. The first two bits of a nontrivial pair are 11 (the cases $t\le1$ are immediate), so the starts agree modulo four. Write them $x<x'$. The carries differ by $x'-x$, so $x'=x+4$. In particular the **larger** carry, for $x$, can lose at most $D-4<1/8$. We only enumerate its prefixes. For a prefix of length $n$ with positions $a$ and $r$ odds, solve

$$
 x\equiv-3^{-r}\sum_{s<r}3^{r-1-s}2^{a_s}\pmod {2^n}.
$$

This uniquely prescribes the word: reducing the affine numerator successively modulo two forces the first parity and then the next after division, and so on. The other word is then forced by running $x+4$. Raising $x$ by $2^n u$ raises their end states by $3^r u$ and $3^{r'}u$ where $r'$ counts odds of the other word. Thus when counts agree equality is lift-invariant.

* **At most 9 even steps.** The full width $C_*-\sum_s2^s/3^{s+1}$ increases with $d$ and $k$. At $d=9$ its infinite sum is $\sum_{s<18}2^{m_s}/3^{s+1}+2^{27}/3^{18}-1<3.767$. No gap of four fits.
* **10 or 11 even steps.** For $t<40$ check the entire high word (87 candidates total). Otherwise the first 20 high odd positions have only four possibilities in each case: maximal, or just one slot $s=18,11,6$ moved left one. In each the last is $19+d$, so **all** $d$ even steps have been spent. Continue by odds through time 40. In seven cases the low word already uses more than $d$ evens. In the remaining case ($d=11$, move slot 11) it uses ten, and at time 40 its state $Y$ and the high word's $X$ satisfy $Y+1=3(X+1)$. This relation persists under every paired lift because the low word has one more odd. It forces equal parities; since the high word has only odds left, the relation persists by $T(X)+1=3(X+1)/2$, and the missing even can never occur.
* **At least 12 even steps.** Feasibility implies $k\ge21$. For $k=21$, necessarily $d=12$, and the finite check below rejects all pairs. For $k\ge22$ the first 22 caps are independent of $d$. The only high prefixes again have no move or one move at 18, 11 or 6. Their final listed odd is at 33, fixing 34 bits. No move and move 18 fail the other word's ballot test. Move 6 forces 23 odds; if $k\ge23$ even **just its first 22** already lose more than $D$. Move 11 alone works: both have 22 odds, $X=Y=9770112830$ for the representative, and the low carry loses exactly $D$. No future loss is affordable. This proves necessity.

For sufficiency append the same maximal remaining positions to both prefixes, then any required terminal zeros. The common target at 34 ranges through a progression with odd step $3^{22}$, so it can be given any prescribed finite continuation by a dyadic congruence. Varying the two original starts together by multiples of $2^t$ preserves the words and equality. Two forbidden residues modulo three leave one for which both starts are units.

## Reproducible certificate

The recursion enumerates **all** lists under the high loss cap; its only early break is by monotonicity of loss when moving a position left. The first 22 caps at $d=12$ are valid for all larger $d$. The call with 100 below tests just the ballot ceiling over 34 letters.

```python
from fractions import Fraction as F
D=F(2191300,531441)
def m(s,d): return min((3**s).bit_length()-1,d+s)
def cost(a,d):
 return sum((F((1<<m(i,d))-(1<<v),3**(i+1)) for i,v in enumerate(a)),F())
def run(a,n):
 P=3**len(a)
 C=sum(3**(len(a)-1-i)*(1<<u) for i,u in enumerate(a))
 x=(-C*pow(P,-1,1<<n))%(1<<n)
 y=x+4;b=[]
 for i in range(n):
  if y%2:
   b.append(i)
   y=(3*y+1)//2
  else:y//=2
 return b, (x*P+C)//(1<<n), y, x
def generate(k,d):
 def rec(a,u):
  s=len(a)
  if s==k:
   yield a;return
  z=m(s,d)
  for i in range(z,a[-1] if a else -1,-1):
   v=u+F((1<<z)-(1<<i),3**(s+1))
   if v>D-4:break
   yield from rec(a+[i],v)
 yield from rec([],F())
def allowed(b,d):
 return all(p<=m(i,d) for i,p in enumerate(b))
def changes(a,d):
 return [s for s,v in enumerate(a) if v!=m(s,d)]
tested=0;found=[]
for d in (10,11,12):
 for k in range(1,40-d):
  if (1<<(k+d))>3**k or (d==12 and k>=22):continue
  for a in generate(k,d):
   tested+=1
   b,X,Y,x=run(a,k+d)
   if len(b)==k and allowed(b,d) and X==Y:
    found.append((d,k,x))
print('short',tested,found)
for d in [10,11]:
 for a in generate(20,d):
  assert a[-1]==19+d
  b,X,Y,x=run(a+list(range(20+d,40)),40)
  print(d,changes(a,d),40-len(b),Y+1==3*(X+1))
for a in generate(22,12):
 assert a[-1]==33
 b,X,Y,x=run(a,34)
 print(12,changes(a,12),x,len(b),allowed(b,100),cost(b[:22],12)>D,X==Y)
 if allowed(b,100) and cost(b[:22],12)<=D:
  assert cost(b,12)==D and X==Y and len(b)==22
  print('hit',x,X)
```

The first output is 91 short checks with no hits (87 for 10 and 11 evens and four for 12). For 10 and 11 evens the zero counts at step 40 are respectively (15,16,14,14) and (21,22,10,12) in recursion order. The unique hit under the last test is (5348744187,9770112830). Its partner's loss is checked as a fraction, not by floating-point rounding.
