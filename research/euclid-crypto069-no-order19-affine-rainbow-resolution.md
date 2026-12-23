# No affine order-19 rainbow resolution in AG(3,7)
Rotation 95/223, 000069 tree 7bf0e65e063355a7e6eb6f2f63afa154eeab3b06. Source title motivates exact finite witness checking only. The problem here is purely finite projective geometry.

**Theorem.** A partition of all affine lines of AG(3,7) into 57 affine-linear rainbow spreads with distinct omitted planes cannot have an affine automorphism of order19. In particular no such partition admits an automorphism group with order divisible by19. This is stronger in a different direction than the peer [no-Singer condition](https://github.com/eliottcassidy2000/abstract-structures/blob/be82b457659f548f9c30645c0c1a741175072600/frontier/moore-negative-affine-resolution-no-singer-invariance.md), which excludes a full projective 57-cycle through a scalar obstruction. Order19 has no scalar obstruction, and its single-orbit partial resolutions really exist; the incompatibility is BETWEEN two orbits.

## Reduction
Any affine scalar transformation preserving the resolution fixes all omitted planes and all line directions, hence each individual line of each rainbow spread. If scalar not 1, its fixed center lies on every invariant line, impossible for a spread. If scalar1 and nonzero translation, only the parallel lines in the translation direction can be fixed. Thus the action on projective directions is faithful.

An affine automorphism of order19 has a fixed affine point by averaging (19 invertible in F7), and we translate it to the origin. Its linear part has order19. Since 19 divides neither 7−1 nor 7²−1 but divides7³−1, this representation is irreducible of dimension3 and conjugate to multiplication by an order19 element of F343. The multiplicative group has a unique subgroup C19 of that order. Hence it suffices to use F7[θ]/(θ³+2) (irreducible since 5 is not a cube), with generator g=1+6θ+θ² of order19 (exactly checked by multiplication). Every projective direction and every omitted plane has orbit length19; any fixed direction gives a scalar eigenvalue in F7×, impossible. In particular there are three orbits of planes, and 2793 affine lines in 147 orbits (each length19, since direction orbits do).

Any C19-invariant resolution must choose one spread above a representative of each of three omitted-plane orbits, completing it by the nineteen translates. A candidate seed is internally valid iff its 49 lines occupy 49 distinct line-orbit labels. If two seeds from different plane orbits have even one common line-orbit label, their translated spread collections intersect and cannot occur together.

## Complete exact finite census
For each plane representative, choose origin, basis of its 2D kernel, and a normalized third vector. Its affine-linear rainbow spreads are exactly the maps f(v)=Mv+b with irreducible M (all 882 such matrices) and 49 shifts. Thus there are 43,218 candidates per plane. Normalize a line by scaling its direction to first nonzero coordinate1 and subtracting a multiple from basepoint to kill that coordinate. Field multiplication is exact modulo θ³+2.
With low-digit-first covectors the three omitted plane orbit reps are 1,7,22; their (w,e1,e2) charts are (1,7,49),(7,1,49),(1,11,49) respectively.
From **each** of the three planes exactly18 of 43218 candidate spreads pass the 49-distinct-line-orbit test. Each pair of pools yields the same histogram of intersections of the 49 orbit labels:
```
11:72, 14:72, 15:36, 17:18, 18:72, 20:18, 22:18, 27:18
```
324 comparisons per pair, none disjoint. In particular one cannot even combine TWO different omitted-plane orbits into a 38-spread partial resolution; every pair collides in at least11 line orbits, i.e. at least209 actual lines after translation. This suffices to prove the theorem. The counts were independently reproduced in JS and Python; no heuristic search.

## Replay (Python)
```python
from itertools import product
from collections import Counter
q=7
V=list(product(range(q),repeat=3))
def add(x,y): return tuple((a+b)%q for a,b in zip(x,y))
def sc(x,t): return tuple(a*t%q for a in x)
def dot(x,y): return sum(a*b for a,b in zip(x,y))%q
def mul(x,y):
    z=[0]*5
    for i in range(3):
        for j in range(3): z[i+j]+=x[i]*y[j]
    for i in (4,3): z[i-3]-=2*z[i]
    return tuple(t%q for t in z[:3])
def norm(x): return sc(x,pow(next(a for a in x if a),-1,q))
def key(u,p):
    u=norm(u); i=next(i for i,a in enumerate(u) if a)
    return u,add(p,sc(u,-p[i]))
one=(1,0,0); g=(1,6,1) # 92 = 1+6*7+1*49
def power(g,n):
    r=one
    for _ in range(n):r=mul(r,g)
    return r
assert power(g,19)==one and g!=one
D=sorted({norm(v) for v in V if any(v)})
linekeys={key(u,p) for u in D for p in V}
labels={}; no=0
for L in sorted(linekeys):
    if L in labels:continue
    u,p=L
    for _ in range(19):
        labels[key(u,p)]=no
        u,p=mul(g,u),mul(g,p)
    no+=1
assert len(labels)==2793 and no==147
gi=power(g,18); basis=[(1,0,0),(0,1,0),(0,0,1)]
def dual(l):return norm(tuple(dot(l,mul(gi,e)) for e in basis))
reps=[]; seen=set()
# same little-endian enumeration
enc=lambda v:v[0]+7*v[1]+49*v[2]
V.sort(key=enc);D.sort(key=enc)
for l in D:
    if l in seen:continue
    reps.append(l)
    for _ in range(19):seen.add(l);l=dual(l)
assert [enc(l) for l in reps]==[1,7,22]
M=[(a,b,c,d) for a,b,c,d in product(range(7),repeat=4)
   if all((x*x-(a+d)*x+a*d-b*c)%7 for x in range(7))]
pools=[]
for l in reps:
    w=next(v for v in V if dot(l,v)==1)
    e1=next(v for v in V if any(v) and dot(l,v)==0)
    e2=next(v for v in V if any(v) and dot(l,v)==0 and norm(v)!=norm(e1))
    vxy=list(product(range(7),repeat=2))
    table={ (x,y):{(i,j):labels[key(add(w,add(sc(e1,x),sc(e2,y))),add(sc(e1,i),sc(e2,j)))]
                    for i,j in vxy} for x,y in vxy}
    masks=[]
    for a,b,c,d in M:
        for s,t in vxy:
            o={table[x,y][(a*x+b*y+s)%7,(c*x+d*y+t)%7] for x,y in vxy}
            if len(o)==49:masks.append(o)
    pools.append(masks)
print("pools",list(map(len,pools)))
for i,j in ((0,1),(0,2),(1,2)):
    print(i,j,sorted(Counter(len(a&b) for a in pools[i] for b in pools[j]).items()))

```

## Links and distinction
- [Peer Singer obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/be82b457659f548f9c30645c0c1a741175072600/frontier/moore-negative-affine-resolution-no-singer-invariance.md) motivates testing the remaining 19-subgroup rather than assuming the full 57.
- [Peer rainbow affine linear rank-two condition](https://app.slack.com/archives/C0CR5PHT4LR/p1798004572530789) supplies the seed chart; [peer q2/3/5 Singer census](https://app.slack.com/archives/C0CR5PHT4LR/p1798004740867579) supplies the orbit-label method. Prior [exact pair histogram](https://github.com/eliottcassidy2000/math/commit/4f00b9029848d6ea0c417ac48d345fc729af2936) gives disjoint fraction25/49 without orbit constraints: the symmetry restriction changes the geometry dramatically.
- [Signed seven-wheel affine asymmetry](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/prouhet-seven-wheel-21-board-affine-asymmetry.md) is a separate sharp seven-field symmetry restriction; both rule out a carrier class but not general existence.
- [Parabolic action-kernel rigidity](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/parabolic-action-kernel-rigidity-and-cohomology-exactness.md) emphasizes recovering the actual faithful quotient before passing to named orbits.
- [Paired projection spreads](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-integral-lattice/paired-projection-spreads-and-smith-gluing.md) warns that individually legal banks need not be jointly compatible; here all 54 individual seeds are legal, none bridges two orbits.

Scope: affine-linear seed charts and affine symmetry, within the conditional AG(3,7) negative Moore equality refinement. Non-affine rainbow spreads, nonsymmetric affine resolutions, nonaffine models of the Steiner design, and the Moore graph existence question are not excluded.
