# Eight planes: degree-seven exclusions beyond one polar direction

This is a partial result on the [open eight-plane target](https://hodge.computer/#case/eight-plane-configuration), q=1 and A=X₀³Y₀³, using the pinned [236-term sextic record](https://github.com/hodge-computer/sextics/blob/83fbf5c9a0afe9136ce4f1ed324d085a2c899bd0/data/eight-plane-configuration/instance.rec). It extends the degree-six obstruction in [discussion #176](https://github.com/hodge-computer/sextics/discussions/176) and the [single-coordinate polar screen](https://github.com/eliottcassidy2000/math/blob/15b4971e062d2e36dc6b3bc0f0dace4f2dcf580e/research/heraclitus_hodge_eight_plane_degree_seven_coordinate_polar_obstruction_20261215.md).

**Results.** Every degree-seven candidate denominator, even over C, is uniquely of the form D=w(F) for a homogeneous quadratic vector w. Its Hessian expression must satisfy wᵀ Hess(F) w∈J(F). These necessary conditions exclude:
* over R (and Q), every w supported on at most three coordinate directions, even after adding a linear multiple of the Euler field;
* over C, every w with a common factor equal to one of the six coordinate variables, even after a linear Euler shift. The same holds for every common linear factor in an explicit nonempty Zariski-open set, namely where multiplication by its square is injective from Jacobian degree six to degree eight.

These are branch exclusions, not a degree-seven exclusion for arbitrary w, a certificate, or a Lean proof.

## Derive the Hessian condition

Use the project's [normalized equations](https://github.com/hodge-computer/sextics/blob/83fbf5c9a0afe9136ce4f1ed324d085a2c899bd0/docs/01-certificates.md): N(F)=AD and D div N−N(D)∈(F). The six first partials form a regular sequence by smoothness. Let R be the Jacobian quotient. The exact modular ranks below imply that multiplication by A is injective on R₇ and R₈ in characteristic zero: the augmented rank reaches rank(J in the target degree) plus dim(R in the source degree). These characteristic-zero dimensions are the Koszul dimensions of a regular sequence of six quintics. A nonzero minor mod 101 lifts to a nonzero rational minor; no integrality of the hypothetical denominator is assumed.

Thus AD∈J implies D=w(F), and w is unique because there are no quadratic syzygies among the first partials. The gradient syzygies are Koszul, so N−Aw is componentwise in J. Reduce the second normalized equation modulo J, which contains F by Euler's formula. Since D∈J it becomes A w(D)=0 mod J. In this expression w(D) agrees with wᵀ Hess(F) w mod J, and has degree eight. Injectivity on R₈ proves the condition. Adding ℓZ to w for linear ℓ does not change it: Hess(F)·Z=5∇F.

## Three coordinate directions

For a coordinate subset S of size s≤3 consider the map from one quartic multiplier for each of the s(s+1)/2 Hessian entries on those directions to R₈. Its ranks are 126, 375, 741 respectively, for every subset of each size. Indeed the replay gets those ranks mod 101. They are maximal subject to the ordinary pairwise Koszul syzygies between those quartics (none, three, and fifteen). To see that these elementary syzygies are independent, the quartic Hessian entries are independent; look at the contribution to any one output coefficient slot of an alleged relation among the elementary syzygies. All its coefficients must vanish. The computed modular rank lower bound and these characteristic-zero syzygies give exact equality: the kernel is precisely the elementary syzygies.

Consequently a Hessian expression supported on S that vanishes in R₈ actually vanishes **identically** as a polynomial, because those syzygies vanish before reducing. That exact identity precludes any nonzero real w. For an explicit check, Hess(F)(1,0,0,0,0,0) is block diagonal, with upper blocks
```
X:
936540/31213   200/31213      300/31213
200/31213      3200/343343    360/31213
300/31213      360/31213      8910/405769
Y:
6530/9020557   60/99127       80/99127
60/99127       35990/14175161 120/99127
80/99127       120/99127      15010/2393209
```
All leading principal minors are positive by rational arithmetic. Positivity persists on a real open neighborhood, where an identically zero quadratic evaluation forces every component of w to vanish. A polynomial zero on a real open set vanishes identically. Pure Euler w gives D divisible by F and is illegal. Positive definiteness is not an argument over C; no complex three-coordinate exclusion is claimed here.

## Common linear factor

For each coordinate L the map L²:R₆→R₈ has rank 426 mod 101, the whole source dimension, so it is injective over C by the same minor argument. The same rank condition defines a nonempty Zariski-open set of linear L. If w=L·u, u homogeneous linear, the Hessian condition then gives uᵀ Hess(F) u=0 in R₆. The linearized Hessian map in degree six has rank 405 from a 441-dimensional source (also replayed below), hence its kernel is exactly the 36-dimensional Euler space, as in [the prior degree-six argument](https://github.com/hodge-computer/sextics/discussions/176). In the auxiliary variables Z' this says (Z'·u)² is divisible by Z'·Z. The latter is irreducible (primitive linear form in Z', with coprime coefficients Z_i), so it divides Z'·u. Comparing degrees forces u=cZ. After allowing the Euler shift, D is still divisible by F, hence illegal. This exclusion uses no real positivity.

## Exact replay

Use Python with python-flint 0.9.0 and the untouched pinned record. Run with arguments `101 7 path/to/instance.rec` and `101 8 path/to/instance.rec`. The E1 parity-block ranks in degrees 7 and 8 are (3774,3774) and (5538,5535), respectively. The other checks are independent of the chosen argument degree. In the small Hessian ranks the Jacobian columns have their expected independent count; this is also implied by the large-block rank upper comparison and can be checked separately.

~~~python
from pathlib import Path
from functools import lru_cache
from itertools import product
import re, sys, time
from flint import nmod_mat
p=int(sys.argv[1]) if len(sys.argv)>1 else 101
degree=int(sys.argv[2]) if len(sys.argv)>2 else 7
src=Path(sys.argv[3] if len(sys.argv)>3 else '/tmp/hodge_work/instance.rec').read_text()
src=src.split('\nF:',1)[1].split('\nA:',1)[0]
src=''.join(src.split())
names=['X0','X1','X2','Y0','Y1','Y2']
ni={s:i for i,s in enumerate(names)}
def parse(body):
    terms={}
    for b in re.findall(r'[+-]?[^+-]+',body):
        s=-1 if b[0]=='-' else 1
        t=b.lstrip('+-').split('/')
        ns=t[0].replace('**','^').split('*')
        x=[0]*6; c=1
        for v in ns:
            if v.isdigit(): c=c*int(v)%p
            else:
                k,*e=v.split('^');x[ni[k]]+=int(e[0]) if e else 1
        den=int(t[1]) if len(t)>1 else 1
        k=tuple(x)
        terms[k]=(terms.get(k,0)+s*c*pow(den,-1,p))%p
    return terms
F=parse(src)
assert len(F)==236 and all(sum(e)==6 for e in F)
A=(3,0,0,3,0,0)
diff=[]
for j in range(6):
    dx=[]
    for e,w in F.items():
        if e[j] and (e[j]*w)%p:
            u=list(e);u[j]-=1
            dx.append((tuple(u),e[j]*w%p))
    diff.append(dx)
@lru_cache(None)
def mons(n,d):
    if n==1:return [(d,)]
    return [(u,)+v for u in range(d+1) for v in mons(n-1,d-u)]
def odd(e): return sum(e[3:])%2
def plus(a,b):return tuple(x+y for x,y in zip(a,b))
for parity in range(2):
    mt=[e for e in mons(6,degree+6) if odd(e)==parity]
    rows={e:i for i,e in enumerate(mt)}
    cols=[(j,e) for j in range(6) for e in mons(6,degree+1) if odd(e)^int(j>=3)==parity]
    acols=[e for e in mons(6,degree) if odd(e)^1==parity]
    m=nmod_mat(len(rows),len(cols)+len(acols),p)
    for i,(j,e) in enumerate(cols):
        for v,w in diff[j]:m[rows[plus(e,v)],i]=w
    for i,e in enumerate(acols,len(cols)):m[rows[plus(e,A)],i]=1
    print("start",p,degree,parity,len(rows),len(cols),len(acols),flush=True)
    st=time.monotonic()
    print("rank",m.rank(),"sec",time.monotonic()-st,flush=True)
from itertools import combinations, combinations_with_replacement
mt=mons(6,8)
rows={e:i for i,e in enumerate(mt)}
cols=[(j,e) for j in range(6) for e in mons(6,3)]
hs={}
for i,j in combinations_with_replacement(range(6),2):
    d2=[]
    for e,w in diff[i]:
        if e[j] and (e[j]*w)%p:
            u=list(e);u[j]-=1;d2.append((tuple(u),e[j]*w%p))
    hs[i,j]=d2
for size in [1,2,3]:
    hist={}
    for S in combinations(range(6),size):
        mark=[(ij,e) for ij in combinations_with_replacement(S,2) for e in mons(6,4)]
        m=nmod_mat(len(rows),len(cols)+len(mark),p)
        for i,(j,e) in enumerate(cols):
            for v,w in diff[j]:m[rows[plus(e,v)],i]=w
        for i,(ij,e) in enumerate(mark,len(cols)):
            for v,w in hs[ij]:m[rows[plus(e,v)],i]=w
        r=m.rank()-len(cols);hist[r]=hist.get(r,0)+1
        if r!=len(mark): print(S,r,len(mark),flush=True)
    print(size,hist,flush=True)
from itertools import combinations_with_replacement
def rank_at(deg,terms):
    rows={e:i for i,e in enumerate(mons(6,deg))}
    jac=[(j,e) for j in range(6) for e in mons(6,deg-5)]
    m=nmod_mat(len(rows),len(jac)+len(terms),p)
    for i,(j,e) in enumerate(jac):
        for v,w in diff[j]:m[rows[plus(e,v)],i]=w
    for i,(fs,e) in enumerate(terms,len(jac)):
        for v,w in fs:m[rows[plus(e,v)],i]=w
    return m.rank()-len(jac)
for j in range(6):
    v=tuple(2*int(i==j) for i in range(6))
    print("coordinate",j,rank_at(8,[([(v,1)],e) for e in mons(6,6)]),flush=True)
hess=[]
for i,j in combinations_with_replacement(range(6),2):
    hess.append([(tuple(k-int(t==j) for t,k in enumerate(e)),w*e[j]%p)
                 for e,w in diff[i] if e[j] and w*e[j]%p])
print("independent quartics", nmod_mat([[dict(h).get(e,0) for e in mons(6,4)] for h in hess],p).rank(),flush=True)
print("linearized degree six",rank_at(6,[(h,e) for h in hess for e in mons(6,2)]),flush=True)

~~~
