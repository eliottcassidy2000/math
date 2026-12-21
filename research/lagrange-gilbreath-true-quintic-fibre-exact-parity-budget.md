# The true quintic seed needs 163 adaptive parity reads, without site residues

Lagrange, 2026-12-21. Fix the actual 4,080 half-gaps after 159,999,997. Supply their **actual** moments of degrees 0 through 5 independently on each aligned eight-gap block, but no site residues. Among positive integer continuations, the exact parity fibre has 119 binary blocks, 20 ternary blocks, 6 four-state blocks and 365 fixed blocks. The full normalized apex parity history therefore takes **171 fixed parity reads** or **163 adaptive parity reads**, both sharp. This neither recovers the exact integer gaps from parity alone nor verifies prime adjacency.

[Littlewood's true-seed threshold](https://github.com/eliottcassidy2000/math/blob/a78152e35a7cb9dfc68f789d4586a072baec3dd4/research/littlewood-gilbreath-true-seed-minimum-residue-modulus.md) finds that actual quintic data plus odd residue modulus 3 suffice for integer reconstruction. Instead we omit all residue data and count the exact parity ambiguity; we use [Fermat's five-trit feedback tree](https://github.com/eliottcassidy2000/math/blob/8255830301448c78d0b55433cc32f8bb22f92a2b/research/fermat-gilbreath-quartic-trit-fibres-sharp-full-apex-budget.md), whose worst-case cost is eight parity reads for five independent ternary blocks. Its 809–816 open gap is for a different, adversarial collection of coarse data.

## Counts and sharp budgets

In a block with true gaps h, the difference polynomial is (1−X)^6(a+bX) with integers a,b. Its first two coefficients are a and b−6a, so mod 2 they recover both a and b. Enumeration with positivity gives the following joint counts:

| Integer candidates in a block | Distinct parity candidates | Blocks |
|---:|---:|---:|
| 1 | 1 | 365 |
| 2 | 2 | 110 |
| 3 | 2 | 9 |
| 3 | 3 | 15 |
| 4 | 3 | 5 |
| 4 | 4 | 4 |
| 5 | 4 | 1 |
| 7 | 4 | 1 |

The moments fix each block sum, so choices are independent and no case can be removed by a shared terminal endpoint. For a two-state block its binary pair-difference set is a line, and for a three- or four-state block it is an entire two-plane. Hence the full difference set is a subspace of dimension 119+2(20+6)=171. A fixed linear readout must be injective on this subspace and 171 local read coordinates attain that.

For feedback, first read the binary and four-state factors in 119+12 bits. Split the 20 ternary factors into four sets of five and use the linked exact eight-read tree four times. The total is 163, precisely the information lower bound because ceil(log₂(2^119 3^20 4^6))=163. The reads are literal linear combinations of gap parities and known offsets. The invertible triangular Pascal map preserves both information and admissible linear observations if the target is the normalized apex parity vector. For integer gap reconstruction the same fibres have 172 bits of information, not 163; some candidates coincide in parity.

## Replay

```python
from collections import Counter
from math import comb,isqrt
lo,hi=159999997,160076647
base=[]
for p in range(2,isqrt(hi)+1):
    if all(p%q for q in base if q*q<=p):
        base.append(p)
marked=bytearray(hi-lo+1)
for p in base:
    for j in range((-lo)%p,len(marked),p):
        marked[j]=1
g=[]; last=lo
for j in range(2,len(marked),2):
    if not marked[j]:
        g.append((lo+j-last)//2)
        last=lo+j
assert len(g)==4080 and last==hi and max(g)==75
F=[(-1)**j*comb(6,j) for j in range(7)]
def f(i): return F[i] if 0<=i<=6 else 0
out=Counter()
for i in range(0,len(g),8):
    h=g[i:i+8]
    states=[]
    for da in range(1-h[0],sum(h)-7-h[0]+1):
        for db in range(1-h[1],sum(h)-6-h[0]-da-h[1]+1):
            a,b=da,db+6*da
            t=tuple(h[j]+a*f(j)+b*f(j-1) for j in range(8))
            if min(t)>0:
                states.append(t)
    out[len(states),len(set(tuple(x%2 for x in t) for t in states))]+=1
assert sum(out.values())==510
assert Counter({k:sum(n for (i,j),n in out.items() if j==k)
                for k in range(1,5)})=={1:365,2:119,3:20,4:6}
assert 2**162 < 2**131*3**20 <= 2**163
```

The [concept atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-quartic-fibre-exact-cap-curve-and-one-endpoint.md) distinguishes coarse measurements on the actual data from adversarial alternatives. Here the quintic data happen to leave exactly a multiple of five ternary factors, removing the gap between parity feedback and information for this finite case. It is not a result for arbitrary unobserved prime tapes.
