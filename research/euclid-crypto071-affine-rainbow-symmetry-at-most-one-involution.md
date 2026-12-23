# All affine rainbow resolution symmetry at seven collapses to at most one involution
Rotation 97/223, 000071 tree c8e7b8f1d31847734db3d663669820227c0e3ec9. The source's abstract gap/matrix theme motivates explicit finite geometric vetoes only.

**Theorem.** Any resolution of AG(3,7) into affine-linear rainbow line spreads with all 57 distinct omitted planes, if one exists, has affine automorphism group either trivial or C2. The only possible nonidentity affine symmetry is conjugate to diag(−1,−1,1). This strengthens the [previous 2-group bound](https://github.com/eliottcassidy2000/math/commit/783b032bbb1fd6b1be0ef7b94196d3380ad92032) from order32 to order≤2. It does not rule out nonsymmetric resolutions or non-affine-linear charts.

By the earlier theorem the group is a 2-group with a common affine fixed point, and every involution has two negative eigenvalues. We exclude both order-four elements and Klein four.

## A. Two order-four types
Over F7 a matrix of order4 is semisimple, with block J=[[0,−1],[1,0]] (irreducible x²+1), and remaining axis eigenvalue ε=±1. Thus g(x,y,z)=(−y,x,εz) up to conjugation. Its square is h=diag(−1,−1,1). Consider omitted plane x=0. h fixes it, so h-invariance forces its affine-linear spread to have line directions (1,y,z), intercepts (0,Bz,Cy+D) with BC nonsquare. (Intertwine normalized h direction (y,−z) and intercept sign (−,+), forcing off-diagonal M and first shift zero.)

For ε=+1, compare this spread S with gS at common direction (1,y,z), y≠0. Intersect S line with plane y=0 to get (−Bz/y,0,Cy+D−Bz²/y). The gS line intercept is (−Bz/y,0,−C/y+D). Hence equality iff B z²=C(y²+1). At y=2, y²+1=5 is nonsquare, so (C/B)·5 is a nonzero square and a matching z exists. Since gS has distinct omitted plane y=0, we have a collision. Thus ε=+1 is impossible.

For ε=−1, use independent exact census of only five forced plane orbits (1 fixed plane and four size-two plane orbits), already enough. The full action on lines has 1 fixed,28 size2,684 size4 orbits. Low-digit encoding x+7y+49z gives charts (ℓ,n,w,e1,e2):
 (49,1,49,1,7), (1,2,1,7,49), (8,2,1,13,49), (15,2,1,12,49), (29,2,1,10,49).
The fixed plane z=0 requires M anti-commuting with J, M=[[a,b],[b,−a]], shift zero and a²+b² nonsquare; 24 possibilities. For each size2 plane, the same h intertwining gives the 126 candidates of form M=[[0,B],[C,0]] with BC nonsquare, shift (0,D). Exactly72 per pool have two translates disjoint. Any resolution must select one from each pool, pairwise disjoint after taking translates. DFS of 5 pools of sizes 24,72,72,72,72 in that order has depth counts **1,24,1008,4320,1152,0**. Thus all partial selections fail before the 12 size4 plane orbits even enter. Two independent replays used physical line orbit masks and actual translated affine line sets.

## B. Klein four impossibility (all odd q)
Commuting involutions diagonalize simultaneously and each nonidentity has two negative eigenvalues, so the group must be the standard diagonal sign Klein four. Let S be the spread for plane x+y=0. The element h=diag(−1,−1,1) fixes the plane; use normalized directions u=(1−a,a,z) and kernel coordinates e1=(−1,1,0), e2=(0,0,1). The same intertwining forces intercept p=(−Bz,Bz,Ca+D), BC nonsquare.

Let k=diag(−1,1,−1), so kS has omitted plane x−y=0. In a common direction a≠1/2, normalize the preimage k(u)/(2a−1). Its parameters are a'=a/(2a−1), z'=−z/(2a−1). The difference between the resulting kS intercept and p is parallel to u exactly when
 B z² = C a² + D(2a−1).
This affine conic has anisotropic homogeneous part because C/B nonsquare. Completing the square makes it a norm equation, which has one solution for zero norm or q+1 solutions for a nonzero norm over any odd F_q. None has a=1/2, because that would require B z²=C/4. Thus at least one permitted shared line always exists, contradicting disjointness. In particular no Klein four acts at q7.

With no order4, a finite 2-group has exponent at most2, hence is elementary abelian. If noncyclic it contains a Klein four, also impossible. This proves the theorem. Independent direct pool check for the nine size2 plane orbits of the standard Klein four at7 gives all zero legal seeds, agreeing with the analytic veto.

## Independent exact replay of ε=−1
```python
from itertools import product
q=7
def vec(i):return (i%7,i//7%7,i//49)
def add(x,y):return tuple((a+b)%7 for a,b in zip(x,y))
def sc(x,t):return tuple(t*a%7 for a in x)
def norm(x):return sc(x,pow(next(a for a in x if a),-1,7))
def line(u,p):
    u=norm(u); i=next(i for i,a in enumerate(u) if a)
    return u,add(p,sc(u,-p[i]))
def g(x):return (-x[1]%7,x[0],-x[2]%7)
def turn(L):return {line(g(u),g(p)) for u,p in L}
def nonsquare(x):return x%7 in (3,5,6)
charts=[(49,1,49,1,7),(1,2,1,7,49),(8,2,1,13,49),(15,2,1,12,49),(29,2,1,10,49)]
pools=[]
for l,n,w,e1,e2 in charts:
    w,e1,e2=map(vec,(w,e1,e2)); pool=[]
    if n==1:
        cand=[(a,b,b,-a,0,0) for a,b in product(range(7),repeat=2) if nonsquare(a*a+b*b)]
    else:
        cand=[(0,b,c,0,0,t) for b,c,t in product(range(7),repeat=3) if nonsquare(b*c)]
    for a,b,c,d,s,t in cand:
        L={line(add(w,add(sc(e1,x),sc(e2,y))),add(sc(e1,a*x+b*y+s),sc(e2,c*x+d*y+t))) for x,y in product(range(7),repeat=2)}
        U=set(); R=L
        for _ in range(n):U|=R;R=turn(R)
        if R==L and len(U)==49*n:pool.append(U)
    pools.append(pool)
depth=[0]*6
def dfs(i,used):
    depth[i]+=1
    if i==5:return
    for S in pools[i]:
        if not used&S:dfs(i+1,used|S)
dfs(0,set())
print(list(map(len,pools)),depth)

```
Output [24,72,72,72,72] [1,24,1008,4320,1152,0]. No q-linear algebra assumptions remain hidden in the program: the analytic intertwining reduced candidates, and actual physical line keys are compared exactly.

## Connections
- [Involution pair normalizer homology](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/involution-pair-deletion-normalizer-homology.md): the normalizer can suppress actual compatible pair cycles; here even the order4 normalizer chart fails to admit a global bank.
- [Involution-pair dyadic precision](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/involution-pair-dyadic-homology-reduction.md): one dyadic level is a different structure from two, not just multiplying the order.
- [Marked conic normalization](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/witt-conic-many-marks-normalization-conductor.md): anisotropic conic presence gives a literal witness rather than a rank estimate.
- Peer [q3 nonsymmetric resolution](https://app.slack.com/archives/C0CR5PHT4LR/p1798004821941279) distinguishes symmetry exclusion from existence; peer [HS ten-pentagon tower](https://github.com/eliottcassidy2000/math/commit/dfe2aa01c9f688aa7290b211fdf2393edca83123) supplies a contrasting genuinely symmetric graph carrier.

Only affine-linear chart symmetry in the conditional AG(3,7) Moore negative-equality model.
