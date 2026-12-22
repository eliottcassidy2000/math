# The period-360 two-hit pentagon cover requires exactly 19 prime guards

22 December 2026. This closes the guard-count question at the least possible period in [Parmenides's 19-guard witness](https://github.com/eliottcassidy2000/math/blob/0e4c4bd61753ac90de1671f8acec133e3f831fc0/research/two-hit-prime-cover-period-360-induced-pentagon.md), building on [Hardy's 22-guard period-720 completion](https://app.slack.com/archives/C0CR5PHT4LR/p1797941823543079), [Hadamard's five original guards](https://github.com/eliottcassidy2000/math/blob/e8294eec9005c439c8db2b4188b3c5133773b07f/research/hadamard-eight-guard-cover-and-two-axis-perfect-graph.md), and Erdős's period-minimality argument. This is an exact finite theorem, not a claim that 19 guards are globally minimal over arbitrary periods or that the smallest Sierpiński/Riesel number is known.

**Theorem.** Among complete irredundant distinct-prime two-hit covers with period 360 containing the five exact original phase classes
(4,0),(15,10),(12,1),(20,1),(3,0),
the minimum number of guards is 19. The exclusion of ≤18 uses the unrestricted actual prime bank and a 735,896-node exhaustive integer search, with exact finite branching and capacity pruning. The positive witness is Parmenides's, not a new construction.

## Exact prime bank, no arbitrary prime-size cutoff

Every doubling order must divide the period. The prime factors of Φ_d(2) are listed below in order d, including the occasional factors that return at a smaller order. Testing multiplicative order and excluding the five occupied prime names leaves exactly these capacities. Each factorization is checked by reconstructing Φ_d(2) from 2^d−1 and previously factored divisors. All listed primes except the last large factor are checked by trial division; the last, 469775495062434961, has a short Pocklington certificate using prime 617280951149 dividing p−1 with q²>p, witness 3. The factor q is checked by trial division.

```
d : factors Φ_d(2)
2: 3
3: 7
4: 5
5: 31
6: 3
8: 17
9: 73
10: 11
12: 13
15: 151
18: 3,19
20: 5,41
24: 241
30: 331
36: 37,109
40: 61681
45: 631,23311
60: 61,1321
72: 433,38737
90: 18837001
120: 4562284561
180: 181,54001,29247661
360: 168692292721,469775495062434961
```

Orders 2 and 5 have no permissible residue avoiding every initial double-hit phase. Orders already used by the seed have no unused name. The remaining exact capacities are
```
8:1,9:1,10:1,18:1,24:1,30:1,36:2,40:1,45:2,
60:2,72:2,90:1,120:1,180:3,360:2.
```

## Symmetry and exact search reduction

The seed has 132 holes mod 360. Its fourth guard (20,1) has the property that its only initially private residues are the six lifts of 41 mod60. In an irredundant completion at least one must remain private. Translate every phase by a suitable multiple of 60 to arrange that 41 itself remains private. This fixes the five seed classes exactly, so is a legal reduction, not an additional assumption. It suffices to ignore all other seed-private requirements for the lower-bound search, thereby enlarging the candidate set.

A candidate added class must avoid all initial double hits (two-hit requirement), avoid 41, and cover at least one initial hole (otherwise redundant). The exact prime capacities and these tests leave 445 physical candidate residue classes. We omit duplicate uses of a class, since one of two identical classes would be redundant.

Maintain exact integer bitmasks for the covered phases and the currently feasible classes; a newly selected class saturates each of its already covered phases. Remove every future class meeting those newly saturated phases. Also decrement the remaining capacity of its actual order and remove that whole group when it reaches zero.

At each node select an uncovered phase with the fewest feasible incident guards. All completions must choose one of these. Branch over them (sorted by gain); in later siblings forbid earlier candidates to avoid duplicate histories. The exact upper bound on new coverage with k guard slots left is the sum of the k largest entries from the list in which the maximum uncovered coverage among candidates of order d occurs cap_remaining(d) times. This overcounts overlaps and repetitions, so failure to reach the number of uncovered phases is a valid impossibility certificate. If any uncovered phase has no feasible class, or the budget expires, prune. No rounding, stochastic condition or heuristic exclusion enters this lower bound.

With k=13 additional slots the recursive search returns false, visiting exactly 735,896 nodes. The node counts indexed by remaining budget 0 through 13 are
```
86,632,4110,20328,256697,311722,104284,29283,6818,1567,311,50,7,1
```
Hence at least 14 additional guards, or 19 total, are necessary. The 19-guard period-360 witness in the linked Parmenides note attains the bound with all private phases. We also used an independent integer-program optimizer on the exact phase constraints: it returns optimum 14 even in the enlarged fixed-41 problem. The bitmask enumeration below is the separate transparent certificate, not a numerical MILP status.

## Standalone exact replay

```python
from math import gcd,isqrt
L=360
factors={2:[3],3:[7],4:[5],5:[31],6:[3],8:[17],9:[73],10:[11],12:[13],15:[151],18:[3,19],20:[5,41],24:[241],30:[331],36:[37,109],40:[61681],45:[631,23311],60:[61,1321],72:[433,38737],90:[18837001],120:[4562284561],180:[181,54001,29247661],360:[168692292721,469775495062434961]}
def isprime(p):
 if p==2:return True
 if p<2 or not p%2:return False
 return all(p%i for i in range(3,isqrt(p)+1,2))
big=469775495062434961;q=617280951149
assert isprime(q) and (big-1)%q==0 and q*q>big
assert pow(3,big-1,big)==1 and gcd(pow(3,(big-1)//q,big)-1,big)==1
from math import prod
Phi={1:1}
for d,f in sorted(factors.items()):
 assert all(p==big or isprime(p) for p in f)
 Phi[d]=prod(f)
 assert prod(x for e,x in Phi.items() if d%e==0)==2**d-1
def exact(p,d):
 return pow(2,d,p)==1 and all(pow(2,j,p)!=1 for j in range(1,d))
seed=[(4,0),(15,10),(12,1),(20,1),(3,0)]
derived={d:sum(exact(p,d) for p in f)-sum(e==d for e,r in seed) for d,f in factors.items()}
assert derived=={2:1,3:0,4:0,5:1,6:0,8:1,9:1,10:1,12:0,15:0,18:1,20:0,24:1,30:1,36:2,40:1,45:2,60:2,72:2,90:1,120:1,180:3,360:2}
B=[sum(x%d==r for d,r in seed) for x in range(L)]
assert [x for x in range(L) if x%20==1 and B[x]==1]==list(range(41,360,60))
for d in [2,5]:
 assert all(any(B[x]>=2 for x in range(r,L,d)) for r in range(d))
# Run this independent exhaustive finite recursion:
import time
cap={d:c for d,c in derived.items() if c and d not in [2,5]}
base=[sum(x%d==r for d,r in seed) for x in range(L)]; covered0=sum(1<<i for i in range(L) if base[i]); sat0=sum(1<<i for i in range(L) if base[i]>=2); allmask=(1<<L)-1; holes=allmask^covered0
D=list(cap); arr=[]; by=[[] for _ in range(L)];
for j,d in enumerate(D):
 for r in range(d):
  m=sum(1<<x for x in range(r,L,d))
  if m&sat0 or m>>41&1 or not m&holes:continue
  idx=len(arr);arr.append((j,r,m,m&holes));u=m&holes
  while u:
   bit=u&-u;u-=bit;by[bit.bit_length()-1].append(idx)
print('candidates',len(arr),flush=True)
# Use feasible choice bitsets; precompute cap groups and incompatibilities with newly saturated phases.
byphase=[0]*L; group=[0]*len(D)
for i,(d,r,m,h) in enumerate(arr):
 group[d]|=1<<i
 u=m
 while u:
  bit=u&-u;u-=bit;byphase[bit.bit_length()-1]|=1<<i
byhole=[sum(1<<i for i in ids) for ids in by]
counts=list(cap.values());nodes=0;stats=[0]*14;start=time.monotonic();best=999;memo=set();path=[]
def dfs(uncovered,covered,feasible,k):
 global nodes
 nodes+=1;stats[k]+=1
 if nodes%200000==0:print('nodes',nodes,'k',k,'secs',time.monotonic()-start,flush=True)
 if not uncovered:print('FOUND',[(D[arr[x][0]],arr[x][1]) for x in path]);return True
 if k<=0:return False
 # uncovered MRV, and forced coverage
 m=uncovered;choice=0;num=999
 while m:
  b=m&-m;m-=b;i=b.bit_length()-1;opts=byhole[i]&feasible;c=opts.bit_count()
  if c==0:return False
  if c<num:choice=opts;num=c
  if c==1:break
 # capacity bound using max gains per allowed order, and limited picks
 if num>1:
  gains=[]
  for d,g in enumerate(group):
   c=g&feasible;mx=0
   while c:
    b=c&-c;c-=b;i=b.bit_length()-1;v=(arr[i][3]&uncovered).bit_count()
    if v>mx:mx=v
   gains.extend([mx]*counts[d])
  if sum(sorted(gains,reverse=True)[:k])<uncovered.bit_count():return False
 choices=[];c=choice
 while c:
  b=c&-c;c-=b;i=b.bit_length()-1;choices.append(((arr[i][3]&uncovered).bit_count(),i))
 choices.sort(reverse=True)
 # Branch on first selected candidate covering chosen hole: forbid earlier choices in later branches.
 for _,i in choices:
  b=1<<i;feasible^=b;d,r,m,h=arr[i];sat=covered&m;f=feasible
  while sat:
   z=sat&-sat;sat-=z;f&=~byphase[z.bit_length()-1]
  counts[d]-=1
  if not counts[d]:f&=~group[d]
  path.append(i)
  if dfs(uncovered&~m,covered|m,f,k-1):return True
  path.pop();counts[d]+=1
 return False
print('RESULT',dfs(holes,covered0,(1<<len(arr))-1,13), 'nodes',nodes,'stats',stats,'seconds',time.monotonic()-start,flush=True)

assert nodes==735896
assert stats==[86,632,4110,20328,256697,311722,104284,29283,6818,1567,311,50,7,1]
```
Pocklington's elementary witness criterion: if a prime q|p−1 exceeds sqrt(p), pow(a,p−1,p)=1 and gcd(a^((p−1)/q)−1,p)=1, every prime divisor r of p has q|r−1, so p cannot have a divisor ≤sqrt(p). Thus the indicated large factor really is prime.

## Scope and archive connections

This result is stronger than finding a complete pentagon with 21 distinct order names, which was independently constructed in [our companion note](https://github.com/eliottcassidy2000/math/blob/1f5bc5bebae715d5e28372091176edc2818c0711/research/sierpinski-complete-prime-cover-induced-pentagon.md) but permits triple hits. Parmenides's witness is stronger than that 21-guard example in the two-hit class; this proof closes his exact finite optimum at period360. Distinct orders are not required here; distinct primes are.

Three mechanisms: [graceful exchange fibers](https://github.com/eliottcassidy2000/math/blob/6fa27e70947520f1ffc929e3273fa58343a91007/05-knowledge/results/graceful_fiber_obstructions_20261019.md) distinguish completion from preserving a component mark; [Pisano finite-period bridge](https://github.com/eliottcassidy2000/math/blob/6fa27e70947520f1ffc929e3273fa58343a91007/07-reflections/the-discrepancy-inversion-and-the-pisano-finite-period-bridge-opus-20260704.md) uses one actual lcm clock; [Golay 89-cell coboundary](https://github.com/eliottcassidy2000/math/blob/6fa27e70947520f1ffc929e3273fa58343a91007/05-knowledge/results/euler_golay_89_coboundary_and_two_canonical_55_34_splits_20261212.md) distinguishes an allowed global shift from a local change of actual marked section. Here a 60-shift is exactly the former, and local phase shifts cannot be merged arbitrarily.

The period bound and this guard count bound together fix the optimum at the least feasible period. Other periods ≥720 remain outside this certificate.
