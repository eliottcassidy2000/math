# An off-clock unit excludes the first ballot collision from the minimum score

Use the [ballot carry and loss](https://github.com/eliottcassidy2000/math/blob/0565f24a4b56349f5dd34944e7faf56e1156f08f/research/collatz-sharp-common-target-ballot-carry-strip.md) there. Here $S$ is any positive score on a component with
$S(u)=2^t3^{-k}S(z)$ when $T^t u=z$ with $k$ odds. For example, on a nonrepeating positive trajectory take the initial value times the convergent product of $1+1/(3x)$ over its odd sites (see the [normalized carry bound](https://github.com/eliottcassidy2000/math/blob/598f697b27e96e73d9ea83fe6342eb8e65fab3e5/research/collatz-thin-orbit-bounded-normalized-carry.md)); the score identity follows by telescoping. Units here are positive odd integers prime to three.

**Theorem.** Two distinct ballot unit starts of minimum score in their component reaching a common hit must have maximum loss at least
$$D_1=6639436/1594323=4.1644233947\ldots.$$
Equality requires the residue pair $7435082747,7435082751\bmod 2^{34}$ with all later odd positions maximal. No existence of a global minimum attaining this lower bound is claimed. The statement is restricted to ballot paths; the finite competitor comparison below needs no divergence assumption.

## The first gate is impossible

Equal scores force equal time and odd count at a common hit by unique factorization. In the earlier sharp case the two starts are $5348744187+2^{34}u$ and four more, $u\ge0$. They reach $9770112830+3^{22}u$ in 34 steps with 22 odds. But
$$3614479015+2^{16}3^{11}u$$
is always an odd unit and reaches **that same integer** in 16 steps with 11 odds. This follows from the representative word 1110110110101101 and the affine lift law. Its score is only $3^{11}/2^{18}$ times either score. The pair relative to the competitor has clock offset $(18,11)$, debt $7\cdot11-4\cdot18=5$ and ratio $2^{18}/3^{11}<128/81$. Any common continuation preserves the obstruction.

## Why no other case intervenes

The computation below classifies every ballot collision with maximum loss $\le D_1$. As in the first proof, the starts differ by exactly four; the smaller start's loss is at most $D_1-4$. Fewer than ten even steps cannot fit this gap, by the width bound in that proof. For time below 40 we check the entire high word. For all longer times use just 40 letters and cap the total even count $d$ at 40: the position cap $m_s=\min(\lfloor s\log_2 3\rfloor,d+s)$ does not change for $s\le40$ beyond that. In particular the stopping option in the recursion is necessary for a possible prefix: the next listed odd must fit at or after time 40. If there is no next odd, $m_k\ge40$ by feasibility and $k+d\ge40$.

For each high prefix the start modulo $2^{40}$ determines the partner's 40 letters. Excesses in position, even count or loss reject. There are precisely two kinds of outputs left:

* They already agree with equal counts at 40. In both short and long checks the smaller start modulo $2^{34}$ is always one of the two named residues. Both pairs already meet at 34. For the remaining pair, the lower carry at 34 is $39966604313/3^{22}$ versus maximum $170650623101/3^{22}$ (the [first of the five pairs](https://github.com/eliottcassidy2000/math/commit/80e791b631f7de2ade6bd8dee34d37a9e5a03654)). The difference is $D_1$, so any subsequent nonmaximal slot would break the budget.
* The high word has spent every even step and the state pair satisfies $Y+1=3^j(X+1)$ where $j>0$ is the partner's surplus odd count. This survives every lift since the two states change in that same ratio. Their parities must agree through the remaining all-odd continuation, preserving the surplus. No collision with equal clocks is possible.

## A limit of this exclusion

The second pair has a jointly unit lift at $u=5$. At its 34-step target no odd unit ancestor with at most 25 odds has strictly better score. The reverse check below tries both possible predecessors. At $(k,t)$ with budget $K$, even the maximum possible remaining gain $(3/2)^{K-k}$ must give a strict improvement or the branch is cut. A multiple of three has only doubling predecessors, none units. At $k=K$ further doubling cannot help. This negative check concerns that target only; additional odd steps or a later common hit are not excluded.

```python
from fractions import Fraction as F
D=F(170650623101-39966604313,3**22)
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

seeds={7435082747,5348744187}
def check(a,t,d):
 b,X,Y,x=run(a,t)
 if not allowed(b,d) or t-len(b)>d or cost(b,d)>D:return 0
 if X==Y and len(a)==len(b):
  assert t>=34 and x%2**34 in seeds and d>=12
  return 1
 if t==40:
  assert t-len(a)==d and len(b)>len(a) and Y+1==3**(len(b)-len(a))*(X+1)
  return 2
 return 0
res=[0,0,0]
for t in range(11,40):
 for d in range(10,t):
  if 3**(t-d)<2**t: continue
  for a in generate(t-d,d):
   res[check(a,t,d)]+=1
print(res)
res=[0,0,0]
for d in range(10,41):
 def rec(a,u):
  s=len(a)
  if m(s,d)>=40:yield a
  for i in range(min(m(s,d),39),a[-1] if a else -1,-1):
   v=u+F((1<<m(s,d))-(1<<i),3**(s+1))
   if v>D-4:break
   yield from rec(a+[i],v)
 for a in rec([],F()):
  res[check(a,40,d)]+=1
print(res)
def rival(z,K):
 def rec(z,k,t):
  if k and z%2 and z%3 and 3**k*2**34>3**22*2**t: return (k,t,z)
  if k==K or not z%3 or 3**K*2**34<=3**22*2**(t+K-k):return
  if z%3==2:
   hit=rec((2*z-1)//3,k+1,t+1)
   if hit:return hit
  return rec(2*z,k,t+1)
 return rec(z,0,0)

assert rival(13581056558+5*3**22,25) is None
print(D)

def evaluate(x,t):
 k=0
 for i in range(t):
  k+=x%2
  x=(3*x+1)//2 if x%2 else x//2
 return k,x
for x,z in [(5348744187,9770112830),(7435082747,13581056558)]:
 for w in [x,x+4]:
  assert evaluate(w,34)==(22,z)
assert evaluate(3614479015,16)==(11,9770112830)
assert 3614479015%6 in [1,5]
assert (7435082747+5*2**34)%9==1
```

Outputs: short [400,24,0], long [395,58,2] (reject, matched, persisting surplus), 6639436/1594323. The two surplus cases have d=11. This is a finite computer-assisted proof of exclusion with an all-length prefix reduction, not a Collatz convergence proof.
