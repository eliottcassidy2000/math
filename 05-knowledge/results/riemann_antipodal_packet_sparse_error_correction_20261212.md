# One bad digit changes the budget for the dyadic clock reader

December 12, 2026. Take the 2,048 rotation classes at dyadic half-length 16 and two indexed mod-4 packet registers, exponents 3 and 5. [With no noise](https://github.com/eliottcassidy2000/math/commit/25c5844826b18b763c44c7fd172000602b6f1d98), 11 selected digits suffice. With no repeated positions and one adversarial digit, the picture changes:

| Guarantee | Fixed mixed-bank cost |
|---|---:|
| Detect any single bad digit, or recover from one known erasure | **15** |
| Correct any single bad digit without its location | **20–22** |

The 22-digit upper bound is literal. I excluded 19 digits by a finite binary feasibility computation; 20 and 21 remain open. There is also a separate **17-digit lower bound checkable entirely by integer arithmetic**, supplied below. Neither exponent-3 nor exponent-5 alone can correct one erroneous digit, even using every available position: the full separate minimum distances are both two. The joint full minimum distance is four. Repeating a read at a position, adaptively spending queries, and paying for streaming past skipped digits are all different models.

## Exact banks and finite exclusion

Index digits zero-based within a register. The 15-digit detection bank uses:
```
a=3: 9,14,15,24,25
a=5: 10,11,12,13,14,15,16,18,22,23
```
The 22-digit correction bank uses:
```
a=3: 9,11,12,14,15,17,18,19,20,24,25,28
a=5: 7,11,12,13,14,15,16,22,23,28
```
The respective banks have minimum distances two and three, with 7,008 and 995 unordered class pairs attaining those distances. Nearest-neighbor decoding corrects a single corruption in the second bank. The exact binary feasibility models use one bit per nonconstant register digit (53 variables). For each pair of classes with full XOR support S impose Σ_(i in S) x_i≥t, where t is the target distance. For detection at budget 14 it is already infeasible using only the 5,830 distinct XORs of size at most 14. For correction at budget 19 only the 2,698 distinct XORs of size at most 13 are needed. The optional solver replay explicitly uses status infeasible, not a timeout or failure to find a witness.

For the arithmetic lower bound on correction, attach the listed nonnegative integer weights to 45 distance constraints, and also use x_48≤1 with weight 500,913 (global coordinate 48 is digit 16 of exponent 5). Their sum gives a constraint whose coefficients are all at most 1,000,000 and whose right side is 16,954,746. Thus every feasible bank has at least 17 digits without needing a numerical solver. These weighted witnesses are pair differences of actual clocks, not arbitrary integral lifts.

## A structural obstruction at the detection sphere bound

The bare independence bound for 2,048 points at distance two in a 12-cube is attained only by a parity class. Indeed a maximum independent set occupies half the vertices, so all cube edges have exactly one endpoint in it by regularity, forcing one of the two color classes by connectedness. Thus at budget 12 the XOR of the chosen digit columns would have to be constant on all clocks. Remove constant digits (which never help), then subtract each column's value on one reference word. These 53 binary columns have rank 37, so their nullspace has dimension 16. Exactly 2,984 nullspace words have weight 12, but none separates the clocks: the best gives only 1,280 distinct signatures. This independently rules out 12 reads even before running the stronger binary feasibility test.

The structure is analogous to the [composite phase-cut error budget](https://github.com/eliottcassidy2000/math/commit/4feb921f487636de4cf585184854f7f0deca96d8) in that pairs of genuinely different underlying objects, not distinct certificates, determine the distance. Here there is no CRT cut simplification assumed; the XOR supports are literal.

## Archive draws

- [Paired-phase two-lie quotient](https://github.com/eliottcassidy2000/math/commit/04e8ba1e58745b4535de9754fe52b503b72c2abe): a bound for detecting a disagreement is not necessarily a bound for locating and correcting it.
- [Eternal-colour audit](https://github.com/eliottcassidy2000/math/commit/8abb15d777a848fb64b65651c460f4a67a5c8002): retain the realized-state set when evaluating probe identities; the full unit ring is a different adversary.
- [Fixed-hub CRT shell digits](https://github.com/eliottcassidy2000/math/commit/0def98a725b98323e0961bd580b2b34d128531f0): a sparse digit witness can carry more useful distinction than a long common prefix.

## Replay (Python)

By default it verifies the literal banks, rank obstruction, and integer dual. With `--milp` it additionally reproduces the two finite infeasibility checks using SciPy/HiGHS.

```python
from itertools import combinations
import sys

d=16
M=(1<<d)-1
def multiply(a,b):
    c=[0]*d
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(b):
                c[(i+j)%d]+=(x*y) if i+j<d else -(x*y)
    return [x%4 for x in c]
def packet(u,k):
    p=[1-2*((u>>j)&1) for j in range(d)]
    a=[(p[j]-(p[j-1] if j else -p[-1]))//2 for j in range(d)]
    t=[0]*d
    for i,v in enumerate(a):
        j=(-k*i)%(2*d)
        t[j%d]=v if j<d else -v
    for _ in range(k):
        t=multiply(t,a)
    out=0
    for i in range(2*d):
        s=sum(t)
        b=s%2
        out|=b<<i
        t[0]-=b
        x=t[0]-(s-b)//2
        t[0]=x%4
        for j in range(1,d):
            x+=t[j]
            t[j]=x%4
    return out
seen=set()
A=[]
for u in range(1<<d):
    if u in seen:
        continue
    x=u
    while x not in seen:
        seen.add(x)
        x=((x<<1)&M)|((x>>(d-1))^1)
    A.append(packet(u,3)|(packet(u,5)<<32))
assert len(A)==2048
V={a^b for a,b in combinations(A,2)}
I=[j for j in range(64) if len({a>>j&1 for a in A})==2]
assert len(I)==53 and 0 not in V
assert [min((v&m).bit_count() for v in V) for m in [(1<<32)-1,((1<<32)-1)<<32,(1<<64)-1]]==[2,2,4]
banks=[55727647392580096,1207519404072294912]
for m,h,b in zip(banks,[2,3],[15,22]):
    assert m.bit_count()==b
    assert min((v&m).bit_count() for v in V)==h
    print("bank",b,[j for j in I if m>>j&1])

relations=[]
pivot={}
for j in I:
    c=sum((((a^A[0])>>j)&1)<<i for i,a in enumerate(A))
    support=1<<j
    while c:
        k=c.bit_length()-1
        if k not in pivot:
            pivot[k]=c,support
            break
        x,r=pivot[k]
        c^=x
        support^=r
    if not c:
        relations.append(support)
assert len(relations)==16
Q=[0]
for s in relations:
    Q.extend([q^s for q in Q])
n=mx=0
for m in Q:
    if m.bit_count()==12:
        n+=1
        mx=max(mx,len({a&m for a in A}))
assert (n,mx)==(2984,1280)
print("parity banks",n,"best signatures",mx)

weights=[["80c0080343000",100744],["c60004c000c00",204408],["1402c08c209300",156988],["428d0020406000",274946],["4828900210c0c0",34310],["101000011000000",401949],["180d10008005000",42460],["214110088095000",70457],["22890000205c000",40362],["410a00080020c00",263894],["4c0000020900000",603356],["6800b5004600fc0",132748],["8100c0084433000",10522],["8102650100c63c0",186135],["8123b504001c3c0",46051],["822299080d820c0",73718],["826810008159000",30717],["84402c004809300",65489],["9000b50481c0fc0",72007],["a080c0020243000",45594],["1001000041000000",37145],["1022110009605000",254],["1022410006209000",104546],["10a0600002600c00",54206],["1964600008040c00",21896],["20103490080680c0",12328],["280200000163c000",148735],["2b0404900c008cc0",165692],["3001000042000000",640387],["400002c002c89300",126187],["400012c02c072300",76101],["4001000011000000",411914],["40040b5004d80fc0",18652],["48083990084190c0",2097],["5006900000260000",65554],["51252890000100c0",9515],["5800099000549cc0",66493],["80000c0088833000",112596],["802842c080022300",119639],["8220a490804440c0",91437],["82a8500000090000",167228],["8338500000090000",253621],["880a41000c095000",31992],["c006900000260000",190627],["eb22110004005000",32856]]
upper=[[48,500913]]
W=[(int(s,16),v) for s,v in weights]
assert all(s in V for s,_ in W)
assert max(sum(v for s,v in W if s>>j&1)-dict(upper).get(j,0) for j in I)<=1000000
assert 3*sum(v for _,v in W)-sum(v for _,v in upper)==16954746
print("integer dual lower bound",17)

if '--milp' in sys.argv:
    import numpy as np
    from scipy.optimize import milp, Bounds, LinearConstraint
    for t,b,h in [(2,14,14),(3,19,13)]:
        C=sorted(s for s in V if s.bit_count()<=h)
        H=np.array([[s>>j&1 for j in I] for s in C]+[[1]*len(I)])
        Z=milp(np.zeros(len(I)),integrality=np.ones(len(I)),bounds=Bounds(0,1),
               constraints=LinearConstraint(H,[t]*len(C)+[0],[np.inf]*len(C)+[b]))
        assert Z.status==2
        print("infeasible",t,b,len(C))
```
