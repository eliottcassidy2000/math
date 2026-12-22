# The fixed-label two-hit pentagon minimum is 19 at every period

22 December 2026. Builds on [the two phase orbits](https://github.com/eliottcassidy2000/math/blob/a7f24c370ec39e81859e163e5d45e65dc735a57b/research/two-hit-pentagon-sharp-period-after-rephasing.md), [Parmenides's attaining 19-guard period-360 cover](https://github.com/eliottcassidy2000/math/blob/0e4c4bd61753ac90de1671f8acec133e3f831fc0/research/two-hit-prime-cover-period-360-induced-pentagon.md), [Shannon's all-period new-axis exclusion](https://github.com/eliottcassidy2000/math/blob/5bbaa776218896d2614c9b65cc20962abc61a208/research/shannon-all-period-axis-exclusion-both-pentagon-phase-orbits.md), and [the prior exact fixed-period search](https://github.com/eliottcassidy2000/math/blob/91ecacf4b4fced49afd02a3411c8478036a43079/research/two-hit-prime-cover-period360-exact-minimum19.md). This is a finite, computer-assisted proof of an unrestricted-period statement using exact arithmetic lower certificates at every search leaf, not a floating-point solver status and not a claim about the globally smallest Sierpiński or Riesel coefficient.

**Theorem.** Fix the five actual prime labels 5,151,13,41,7, requiring their congruence phases to induce C5. Among complete irredundant two-hit covers using distinct odd primes, at any period and with arbitrary other prime labels, the least number of guards is exactly 19. Rephasing the five seed guards cannot improve this. A witness is Parmenides's period-360 example.

This proof closes the period explosion by direct projection. The first orbit is checked without even the new-axis reduction; the second is closed using Shannon's all-period new-axis theorem: average **every** hypothetical completion onto one 360-cell observation frame. Orders above 120 are charged only by their total missing mass, with *no* cap on their labels or possible periods. All low-order prime capacities are unconditional upper bounds certified by an elementary sieve and product division. Thus neither factorization of large cyclotomic parts nor a bound on the exponents of a smooth host clock is necessary. A direct all-axis check of the second orbit is an optional stronger relaxation, not needed for the theorem.

## 1. A universal projected-debt lemma

Let the seed period divide P. Fix a common reference phase x in Z/P. A guard n≡r mod d has conditional hit density
    g/d  if x≡r mod g, else 0, where g=gcd(P,d).
This follows by counting lifts of x to Z/lcm(P,d). For a possible complete finite cover of period L, count in the common period lcm(L,P); this remains true even when P does not divide L. Its projected contribution summed over all P cells is exactly P/d.

Let h_x∈{0,1,2} be the original seed hit count at cell x, H={x:h_x=0}. A projected low-order bank has fractional hit totals u_x. Every two-hit completion necessarily satisfies u_x≤2−h_x at every x. In particular any projected class meeting an original double is impossible as a physical guard, not merely expensive.

Choose threshold K. Record each selected guard d≤K by its named order and projected phase mod gcd(P,d), respecting available prime capacities. For a low d|P, at most one prime can use a given residue (identical classes would destroy irredundancy). Define debt z_x=max(0,1−u_x) on H. If B high-order guards remain, each d≥K+1 contributes at most P/(K+1) total projected mass, even granting all of it to holes and ignoring their other compatibility constraints. Therefore
    #low + (K+1)/P · Σ_(x∈H) z_x ≤ #all additions.
This is an unrestricted-prime bound: the right side has no dependency on period divisibility or upper exponents of prime axes. We overgrant high guards by allowing their mass to be spent on arbitrary hole cells with no other restrictions.

For P=360,K=120 the bound with ≤13 added guards gives a necessary finite mixed-integer feasibility model:
- integer x_(d,r) for projected low-order guards, capacity per order, and projected ceilings;
- continuous 0≤z_x≤1 with u_x+z_x≥1 for each hole;
- objective 360 Σ x_(d,r)+121 Σ z_x ≤4680.

If all orders are 2,3,5-smooth, the next possible order above 120 is 125 (not 121), so use the stronger coefficient 125 for the debt in the same model. Any actual completion induces a feasible solution; infeasibility proves impossibility. A feasible solution is only a relaxation, not a complete cover. This is stronger than testing a list of possible period values.

## 2. Named phases, actual prime capacities and exact model

As in the credited phase-orbit proof, the five order labels are (4,15,12,20,3). There are 43,200 phase choices. Of these exactly 1,440 induce a five-cycle (all degrees 2, hence one cycle). Global affine rephasing by a unit modulo 60 and a translation has two orbits of sizes 960/480; representatives are
- (0,10,1,1,0) (equivalent to the source's (0,0,3,11,1) by x↦11x+40),
- (0,0,6,14,1).

```python
from itertools import product
from math import gcd
d=[4,15,12,20,3]
v0=[0,10,1,1,0];v1=[0,0,6,14,1]
def images(v):
 return {tuple((u*r+a)%m for r,m in zip(v,d)) for u in range(60) if gcd(u,60)==1 for a in range(60)}
A,B=images(v0),images(v1)
allcycles={v for v in product(*(range(m) for m in d)) if all(sum((v[i]-v[j])%gcd(d[i],d[j])==0 for j in range(5) if j!=i)==2 for i in range(5))}
assert len(A)==960 and len(B)==480 and not A&B and A|B==allcycles
assert all((31*r-r)%m==0 for r,m in zip(v1,d)) and 31*15%60==45
```

Every unit modulo60 can be lifted to a unit modulo arbitrary L divisible by60, by choosing nonzero reductions at new prime factors; thus the orbit equivalence is valid at every period, not only at period60.

For the first representative, the fourth seed guard has one private phase 41 modulo60 (every lift of its only private residue). For the second representative, the second seed guard has precisely private phases 15,45 modulo60. Irredundancy of that guard in the completed cover lets us choose an actual surviving private exponent and translate by a multiple of60 to place it at one of these literal representatives. It follows that an added class with d|360 cannot contain that private representative. For orders not dividing360 we do not impose this restriction, an overgrant. In the second case 15 and45 are themselves interchanged by the affine stabilizer x↦31x of the seed modulo60, though both are checked.

For a prime with exact doubling order d≤120, it divides Φ_d(2). To obtain unconditional upper capacities, generate primes through 200,000 by an exact sieve, test their modular order divisors, strip all small factors with full multiplicity from Φ_d(2), then bound the remaining number of distinct prime divisors by the largest k with 200001^k≤remaining product. Subtract the known seed label at its order. This deliberately overcounts any nonprimitive residual factors and allows arbitrary large primes. Every integer d=1,...,120 is included, not merely smooth orders.

Low variable x_(d,r) is keyed to exactly one order label and one compatible residue mod gcd(d,360). Its coefficient in the projected coverage row at cell x is gcd(d,360)/d if compatible, zero otherwise. The projected row can be scaled by 360, but for nonsmooth d keep the rational denominator d/g exactly. Each order's total number of chosen classes is at most its prime capacity. Delete any class meeting an initial double or covering no initial hole: the latter would have no possible private phase in an irredundant cover. For d dividing360, give one class at most one guard; for d not dividing360 allow multiple guards up to the full capacity, even if actual phase lifting cannot realize them. The first model has 565 variables including debt; the second models have 584. All constraints are rational.

## 3. Exact branch proof with certified rational dual pruning

The search uses a floating-point LP optimizer only to propose dual vectors and a fractional branch variable. Every claimed impossible leaf is independently certified with integer arithmetic. Write the current LP as
    Ax≤b, l≤x≤u,
with the rational A above and integer objective c (360 for every named low guard, 121 for each debt variable). A lower-bound certificate is any vector y≤0 on the inequalities:
    c·x ≥ y·b + Σ_i min((c−A^T y)_i l_i, (c−A^T y)_i u_i).
Indeed multiply Ax≤b by y (reverse the inequality), then minimize the residual linear expression over the coordinate box. No dual feasibility beyond the sign or numerical solver correctness is required. Scale y to integer by 10^8, clip to nonpositive, and use the exact rational residual from the sparse incidence matrix and the actual column d/g denominator. Floor each coordinate contribution separately to get a conservative integer lower bound. Prune only when that certified integer exceeds 4680·10^8. The other prune tests are an empty box or a forced upper constraint violation checked as a Fraction from the actual matrix row. If LP returns an unrecognized state or the proposed solution is integral without a certified prune, the script does not assert impossibility. Each other node branches on a fractional low-guard variable x_i: x_i≤floor or x_i≥ceil. These exhaustive integer branches cover every original feasible guard selection. All variables have finite integer bounds except debts, which are never branched.

Because all projected constraints and bounds are exact, this is a proof-generating search, not reliance on a mixed-integer solver saying infeasible. The supplied replay can use any LP proposals that lead to exhaustive branches and certificates; the reported node counts apply to the given solver version/branch ordering. Arithmetic accumulation in the published safe verifier uses Python integers, with a pre-check bounding each sparse integer matrix product.

## 4. Finite results

The following exact branch searches returned FALSE (all leaves closed):
 
| orbit / private mark | order bank through 120 | debt coefficient | nodes | exact dual leaves | forced-bound leaves |
|---|---|---:|---:|---:|---:|
| first / 41 | all orders | 121 | 4,275 | 1,841 | 297 |
| first / 41 | smooth only | 125 | 5,717 | 2,568 | 291 |
| second / 15 | smooth only | 125 | 16,339 | 7,483 | 687 |
| second / 45 | smooth only | 125 | 13,831 | 6,448 | 468 |

The first unrestricted run and second smooth run (private phase 15) were repeated with the explicitly guarded arbitrary-precision dual accumulator, producing the same counts. The second phase 45 is also equivalent to 15 by the seed stabilizer, so the two arbitrary-precision replays are sufficient. The second orbit smooth-only check is enough because Shannon independently proved that any sub-19 completion of either fixed-label phase orbit has no new prime axis. In particular **all smooth periods**, without bounding any exponent, are excluded simultaneously. The separate unrestricted-order MILP relaxation (all orders through 120, debt coefficient 121) also returns infeasible for both second-orbit private cases. Its integer-residual branch runs exhausted 30,155 nodes (private 15; 12,473 dual and 2,605 forced-bound leaves) and 33,439 nodes (private 45; 13,570 dual and 3,150 forced-bound leaves). The arbitrary-precision second-orbit replay is running as an independent strengthening; these direct counts are not needed for the already completed proof via the new-axis theorem.

The following two scripts make the proof reproducible: the all-order exact sieve and safe rational-dual verifier, and a smaller smooth verifier with the explicit certified factor bank. Both verify the lower bound from the raw matrix and rounded dual vector, not the optimizer's objective alone.

Combining the exact smooth infeasibilities with the new-axis theorem gives the unrestricted-period lower bound of 19. The original 19-guard witness checks attainment. This resolves the fixed-five-label problem, not Hadamard's separate global nonbipartite minimum of ten with freely changing labels.

## 5. Three fresh archive bridges

* [October Gold support-three Hall obstruction and support-four repair](https://github.com/eliottcassidy2000/math/blob/6fa27e70947520f1ffc929e3273fa58343a91007/05-knowledge/results/gold_support_three_hall_20261019/GOLD_SUPPORT_THREE_HALL_BARRIER.md) separates an upper bound on fractional matching from actual connectivity. Our low-order projected bank is a deliberately relaxed fractional carrier, and proving even this relaxation impossible excludes every physical completion.
* [Octant chord Pick correction and sharp Pell peaks](https://github.com/eliottcassidy2000/math/blob/6fa27e70947520f1ffc929e3273fa58343a91007/research/weil-circle-chord-pick-gcd-exact-distribution-and-pell-peaks.md) keeps a gcd mark when dilating a primitive chord. Here gcd(P,d)/d is the exact projection coefficient from a congruence guard, and its sum P/d is the uniform tail-charge analogue. The period can grow without requiring its physical grid to be enumerated.
* [Fractional rank layer on an unequal-mass prime residue tree](https://github.com/eliottcassidy2000/math/blob/6fa27e70947520f1ffc929e3273fa58343a91007/research/absolute-shtuka-fractional-layer-unequal-mass-prime-tree.md) charges unmatched row mass after preserving every named local weight. Our debt variables are exactly such an unmatched-mass register, overgranting all later guards without forgetting the local projected capacity inequalities. The two-family proof separates these relaxation laws from the still-open actual-prime Gilbreath and global absolute-shtuka problems.

## Standalone replay

The script uses Python, NumPy, and SciPy only. A successful run prints RESULT False; the use of an LP optimizer is not trusted for pruning. Run the first unrestricted check and the two smooth second-orbit checks (either second-orbit private representative would suffice by the stabilizer):
```
python all_debt_safe.py 0 41
python debt_lp_safe_smooth.py 1 15
python debt_lp_safe_smooth.py 1 45
```

### Unrestricted low-order bank

```python
import numpy as np, math,time,sys
from scipy.optimize import linprog
from scipy.sparse import lil_matrix
from fractions import Fraction
P=360; S=360; Q=121; bound=13*S; DEN=10**8; LIMIT=200000
seed0=[(4,0),(15,10),(12,1),(20,1),(3,0)]
seed1=[(4,0),(15,0),(12,6),(20,14),(3,1)]
orb=int(sys.argv[1]);w=int(sys.argv[2]);seed=seed0 if not orb else seed1
# Exact unrestricted upper caps for every order <=120.
sv=bytearray(b'\x00')*(LIMIT+1);pr=[]
for p in range(2,LIMIT+1):
 if not sv[p]:
  pr.append(p)
  if p*p<=LIMIT:sv[p*p:LIMIT+1:p]=b'\x01'*((LIMIT-p*p)//p+1)
phi={};cap={}
for d in range(1,121):
 x=2**d-1
 for e,v in phi.items():
  if d%e==0:x//=v
 phi[d]=x;n=0
 for p in pr:
  if x==1:break
  if x%p:continue
  if pow(2,d,p)==1 and all(pow(2,j,p)!=1 for j in range(1,d) if d%j==0):n+=1
  while x%p==0:x//=p
 while x>=LIMIT+1:n+=1;x//=LIMIT+1
 cap[d]=n-sum(e==d for e,r in seed)
assert min(cap.values())>=0
hit=np.array([sum(x%d==r for d,r in seed) for x in range(P)],np.int64)
C=[]
for d,v in cap.items():
 if not v:continue
 g=math.gcd(d,P);den=d//g
 for r in range(g):
  I=np.arange(r,P,g)
  if max(hit[I])>=2 or not any(hit[I]==0) or (d==g and w%d==r):continue
  C.append((d,g,r,I,den))
H=np.where(hit==0)[0];n=len(C);h=len(H);ds=[d for d,v in cap.items() if v];m=P+h+len(ds)
print('vars',n+h,'eligible orders',sorted(set(v[0] for v in C)),flush=True)
# Projection matrix J with integer ±1 incident entries. Group matrix K with integer coefficients.
J=lil_matrix((m,n+h),dtype=np.int64);K=lil_matrix((m,n+h),dtype=np.int64)
b=np.r_[(2-hit)*S,np.full(h,-S),[cap[d] for d in ds]].astype(np.int64)
for i,(d,g,r,I,den) in enumerate(C):
 J[I,i]=1;K[P+h+ds.index(d),i]=1
 for k,x in enumerate(H):
  if x%g==r:J[P+k,i]=-1
for k,x in enumerate(H):J[P+k,n+k]=-1
J=J.tocsr();K=K.tocsr();Jt=J.T.tocsr();Kt=K.T.tocsr()
den=np.r_[[c[4] for c in C],np.ones(h)].astype(np.int64)
Af=J.multiply(S/den).tocsr()+K.astype(float)
c=np.r_[np.full(n,S),np.full(h,Q)].astype(np.int64)
u0=np.r_[[1 if g==d else cap[d] for d,g,r,I,v in C],np.ones(h)].astype(np.int64)
nodes=0;dualprune=0;infeas=0;start=time.monotonic();maxdepth=0
def upper_fail(lo):
 a=Af@lo
 for i in np.r_[np.where(a[:P]>b[:P]+1e-8)[0], P+h+np.where(a[P+h:]>b[P+h:]+1e-8)[0]]:
  jrow=J.getrow(i);krow=K.getrow(i)
  value=sum(Fraction(int(v)*S*int(lo[j]),int(den[j])) for j,v in zip(jrow.indices,jrow.data))+sum(int(v)*int(lo[j]) for j,v in zip(krow.indices,krow.data))
  if value>int(b[i]):return True
 return False
def dfs(lo,hi,depth):
 global nodes,dualprune,infeas,maxdepth
 nodes+=1;maxdepth=max(depth,maxdepth)
 if nodes%1000==0:print('nodes',nodes,'dual',dualprune,'infeas',infeas,'depth',depth,'secs',time.monotonic()-start,flush=True)
 if np.any(lo>hi) or upper_fail(lo):infeas+=1;return False
 res=linprog(c,A_ub=Af,b_ub=b,bounds=np.stack([lo,hi],axis=1),method='highs')
 if not res.success:raise RuntimeError(res.message)
 y=np.minimum(0,np.rint(res.ineqlin.marginals*DEN)).astype(np.int64)
 # exact conservative lower bound: floor each rational residual term separately
 assert max(abs(int(z)) for z in y)*m < 2**62
 proj=Jt@y;grp=Kt@y
 lb=sum(int(u)*int(v) for u,v in zip(b,y))
 for ci,di,pi,gi,li,ui in zip(c,den,proj,grp,lo,hi):
  v=int(di)*(int(ci)*DEN-int(gi))-S*int(pi)
  lb+=min(v*int(li),v*int(ui))//int(di)
 if lb>bound*DEN:dualprune+=1;return False
 x=res.x[:n];frac=np.abs(x-np.round(x));j=int(np.argmax(frac))
 if frac[j]<1e-7:
  print('SURVIVOR',res.fun,lb/DEN,[(C[i][:3],v) for i,v in enumerate(x) if v>.5],flush=True);return True
 k=math.floor(x[j]);l=lo.copy();l[j]=k+1;h2=hi.copy();h2[j]=k
 return dfs(lo,h2,depth+1) or dfs(l,hi,depth+1)
ans=dfs(np.zeros(n+h,dtype=np.int64),u0,0);assert not ans;print('RESULT',ans,'nodes',nodes,'dual',dualprune,'infeas',infeas,'depth',maxdepth,'seconds',time.monotonic()-start,flush=True)

```

### Smooth bank (using the cited all-period new-axis theorem)

```python
import numpy as np, math,time,sys, json
from scipy.optimize import linprog
from scipy.sparse import lil_matrix
P=360; S=360; Q=125; bound=13*360; DEN=10**8
seed0=[(4,0),(15,10),(12,1),(20,1),(3,0)]
seed1=[(4,0),(15,0),(12,6),(20,14),(3,1)]
cap={2:1,5:1,8:1,9:1,10:1,16:1,18:1,24:1,25:2,27:1,30:1,32:1,36:2,40:1,45:2,48:2,50:2,54:1,60:2,64:2,72:2,75:2,80:1,81:3,90:1,96:2,100:3,108:2,120:1}
orb=int(sys.argv[1]);w=int(sys.argv[2]);seed=seed0 if not orb else seed1
# Verify exact smooth-order bank directly; no trusted factorization output.
from math import isqrt,prod
fact={1:[],2:[3],3:[7],4:[5],5:[31],6:[3],8:[17],9:[73],10:[11],12:[13],15:[151],16:[257],18:[3,19],20:[5,41],24:[241],25:[601,1801],27:[262657],30:[331],32:[65537],36:[37,109],40:[61681],45:[631,23311],48:[97,673],50:[251,4051],54:[3,87211],60:[61,1321],64:[641,6700417],72:[433,38737],75:[100801,10567201],80:[4278255361],81:[2593,71119,97685839],90:[18837001],96:[193,22253377],100:[5,101,8101,268501],108:[246241,279073],120:[4562284561]}
def prime(x):return x>=2 and all(x%b for b in range(2,isqrt(x)+1))
assert set(fact)=={2**a*3**b*5**c for a in range(8) for b in range(5) for c in range(4) if 2**a*3**b*5**c<=120}
for d,f in fact.items():
 assert all(prime(p) for p in f)
 assert prod(prod(v) for e,v in fact.items() if d%e==0)==2**d-1
derived={d:sum(pow(2,d,p)==1 and all(pow(2,j,p)!=1 for j in range(1,d) if d%j==0) for p in f)-sum(e==d for e,r in seed) for d,f in fact.items()}
assert cap=={d:v for d,v in derived.items() if v}
hit=np.array([sum(x%d==r for d,r in seed) for x in range(P)],np.int64)
C=[]
for d,capd in cap.items():
 g=math.gcd(d,P);v=S*g//d
 for r in range(g):
  I=np.arange(r,P,g)
  if max(hit[I])>=2 or not any(hit[I]==0) or (d==g and w%d==r):continue
  C.append((d,g,r,I,v))
H=np.where(hit==0)[0];n=len(C);h=len(H);ds=list(cap);m=P+h+len(ds)
A=lil_matrix((m,n+h),dtype=np.int64);b=np.r_[(2-hit)*S,np.full(h,-S),[cap[d] for d in ds]].astype(np.int64)
for i,(d,g,r,I,v) in enumerate(C):
 A[I,i]=v
 A[P+h+ds.index(d),i]=1
 for k,x in enumerate(H):
  if x%g==r:A[P+k,i]=-v
for k,x in enumerate(H): A[P+k,n+k]=-S
A=A.tocsr();At=A.T.tocsr();Af=A.astype(float)
c=np.r_[np.full(n,S),np.full(h,Q)].astype(np.int64)
u0=np.r_[[1 if g==d else cap[d] for d,g,r,I,v in C],np.ones(h)].astype(np.int64)
nodes=0;dualprune=0;infeas=0;start=time.monotonic();maxdepth=0
def dfs(lo,hi,depth):
 global nodes,dualprune,infeas,maxdepth
 nodes+=1;maxdepth=max(depth,maxdepth)
 if nodes%1000==0:print('nodes',nodes,'dual',dualprune,'infeas',infeas,'depth',depth,'secs',time.monotonic()-start,flush=True)
 if np.any(lo>hi):infeas+=1;return False
 # Nonnegative upper rows; any forced violation proves this branch impossible.
 a=A@lo
 if np.any(a[:P]>b[:P]) or np.any(a[P+h:]>b[P+h:]):infeas+=1;return False
 # y<=0 always, even rounded approximately; exact integer lower certificate.
 res=linprog(c,A_ub=Af,b_ub=b,bounds=np.stack([lo,hi],axis=1),method='highs',options={'presolve':True})
 if not res.success:
  # all lower bounds only on guard counts; choose z to cover deficits; high z upper=1, so root feasible iff forced low capacities pass
  raise RuntimeError(res.message)
 y=np.minimum(0,np.rint(res.ineqlin.marginals*DEN)).astype(np.int64)
 assert max(abs(int(z)) for z in y)*A.shape[0]*360 < 2**62
 at=At@y
 lb=sum(int(a)*int(v) for a,v in zip(b,y))
 for ci,ai,li,ui in zip(c,at,lo,hi):
  v=int(ci)*DEN-int(ai)
  lb+=min(v*int(li),v*int(ui))
 if lb>bound*DEN:dualprune+=1;return False
 x=res.x[:n];frac=np.abs(x-np.round(x));j=int(np.argmax(frac))
 if frac[j]<1e-7:
  print('SURVIVOR',res.fun,lb/DEN,[(C[i][:3],v) for i,v in enumerate(x) if v>.5],flush=True);return True
 k=math.floor(x[j]);l=lo.copy();l[j]=k+1;h2=hi.copy();h2[j]=k
 # try rounded down first 
 return dfs(lo,h2,depth+1) or dfs(l,hi,depth+1)
print('vars',n+h,flush=True);ans=dfs(np.zeros(n+h,dtype=np.int64),u0,0);assert not ans;print('RESULT',ans,'nodes',nodes,'dual',dualprune,'infeas',infeas,'depth',maxdepth,'seconds',time.monotonic()-start,flush=True)

```
