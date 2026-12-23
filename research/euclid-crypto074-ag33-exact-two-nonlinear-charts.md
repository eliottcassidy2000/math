# Exactly two nonlinear charts are necessary and sufficient in AG(3,3)
Rotation 100/223, 000074 tree c057a3cb00f7078741f6df12b57476027999a34a. Source title only motivates exact finite refutation and witness checking; mathematics below is a small Steiner resolution, not cryptography.

**Theorem.** A full rainbow resolution of AG(3,3) with all thirteen distinct omitted planes exists with exactly two nonlinear charts and eleven affine-linear charts, and this is optimal. The peer's prior explicit general resolution used seven nonlinear charts. The preceding [all-affine exclusion](https://github.com/eliottcassidy2000/math/commit/4373b18dc55dcc5cd1d31c7e9aebfd08a59a24) proves at least one, the new ternary line-weight certificate proves one is impossible, and an explicit two-chart defect witness attains the minimum.

## Ternary obstruction
Encode F3³ by x+3y+9z, order all 117 physical lines by the integer key 27 times normalized projective direction plus canonical intercept (normalize first nonzero direction coordinate to 1, remove that intercept coordinate along direction). The following 117 ternary digits in that order are a line-weight vector:
```
100000000000002002000002011000002002001000111002201122010102000011210122012001102022202020020220010020101222010001212
```
Covector plane labels, using same normalization, are 1,3,4,7,9,10,12,13,16,19,21,22,25. Their baseline spread weights modulo3 respectively are
 (2,1,2,2,1,1,1,1,0,1,1,1,2).
Enumerate the permutations f of nine labels for each normalized affine chart satisfying det(v−w,f(v)−f(w))≠0 for all distinct v,w. This exact test is equivalent to disjoint lines and forces f injective, so exhaustive backtracking yields all 648 possibilities, 162 affine-linear, 486 nonlinear. On EACH of the thirteen planes:
* all 162 affine charts have exactly its baseline weight;
* 243 nonlinear charts have baseline+1, and 243 have baseline−1 modulo3.
The total weight of all 117 lines equals the sum of the thirteen baseline weights modulo3 (both 1). Any resolution with exactly one nonlinear chart thus fails the weight identity by a nonzero residue. Combined with all-affine exclusion, minimum≥2. The calculation is characteristic-specific: GF(2) and the tested primes5,7,11 yielded no analogous nonzero nonlinear syndrome in the affine-difference quotient. GF(3) yields this single marked necessary phase direction; the explicit digits make the refutation independent of how it was discovered.

## Exact witness, two nonlinear charts
The omitted plane labels and their nine output digits (input index x+3y) are:
```
1  036274185  (nonlinear)
3  048561723
4  147036258
7  318750264
9  381705246
10 236058174  (nonlinear)
12 273165084
13 852174306
16 528174630
19 723048561
21 705381246
22 426318507
25 603147582
```
For each covector ℓ choose least nonzero kernel vector e, least kernel vector f outside its span, and least vector w with ℓ·w=1. The line for input x+3y, output i+3j is direction w+x e+y f, intercept i e+j f. The thirteen charts give all117 distinct lines. The two nonlinear charts have opposite signed weight phases. All other charts affine.

We discovered this witness by normalizing the first nonlinear chart (the explicit first string), then branching with a budget of one remaining nonlinear chart of opposite syndrome. The 486 nonlinear charts for a given omitted plane form one orbit under the plane-stabilizing affine changes (23,328 possible changes; exact orbit size486), so this normalization is natural though not needed to certify the explicit result. Exact cover found the displayed witness after just206 nodes.

## Standalone verification (Python)
This verifies the lower-bound certificate against ALL 13·648=8424 chart/plane combinations and the full witness. It uses ordinary small-integer modular arithmetic. The preceding all-affine theorem supplies the separate zero-nonlinear case.
```python
from collections import Counter
from itertools import product
def mod(x):return x%3
def vec(i):return (i%3,i//3%3,i//9)
def enc(v):return sum((x%3)*3**i for i,x in enumerate(v))
def sc(v,t):return tuple(t*x%3 for x in v)
def add(x,y):return tuple((a+b)%3 for a,b in zip(x,y))
def dot(x,y):return sum(a*b for a,b in zip(x,y))%3
def norm(v):return sc(v,pow(next(x for x in v if x),-1,3))
def key(u,p):
    u=norm(u); k=next(i for i,x in enumerate(u) if x)
    return 27*enc(u)+enc(add(p,sc(u,-p[k])))
def dv(a,b):return ((a%3-b%3)%3,(a//3-b//3)%3)
def add2(x,y):return ((x%3+y%3)%3)+3*((x//3+y//3)%3)
def sc2(x,t):return (x%3*t%3)+3*(x//3*t%3)
maps=[]
def gen(A):
    if len(A)==9:
        b=A[0];u=add2(A[1],sc2(b,2));v=add2(A[3],sc2(b,2))
        affine=all(x==add2(b,add2(sc2(u,i%3),sc2(v,i//3))) for i,x in enumerate(A))
        maps.append((A,affine));return
    k=len(A)
    for j in range(9):
        if j in A:continue
        if all((dv(k,i)[0]*dv(j,x)[1]-dv(k,i)[1]*dv(j,x)[0])%3 for i,x in enumerate(A)):
            gen(A+(j,))
gen(())
assert len(maps)==648
V=[vec(i) for i in range(27)]
D=[u for u in V if any(u) and norm(u)==u]
L=sorted({key(u,p) for u in D for p in V})
idx={k:i for i,k in enumerate(L)}
W=list(map(int,"100000000000002002000002011000002002001000111002201122010102000011210122012001102022202020020220010020101222010001212"))
B=[2,1,2,2,1,1,1,1,0,1,1,1,2]
witness={1:"036274185",3:"048561723",4:"147036258",7:"318750264",9:"381705246",10:"236058174",12:"273165084",13:"852174306",16:"528174630",19:"723048561",21:"705381246",22:"426318507",25:"603147582"}
used=set(); nlin=[]
for k,l in enumerate(D):
    w=next(u for u in V if dot(l,u)==1)
    e=next(u for u in V if any(u) and dot(l,u)==0)
    f=next(u for u in V if any(u) and dot(l,u)==0 and norm(u)!=norm(e))
    T=[[idx[key(add(w,add(sc(e,x),sc(f,y))),add(sc(e,i),sc(f,j)))]
        for j in range(3) for i in range(3)] for y in range(3) for x in range(3)]
    hist=Counter()
    for A,aff in maps:
        S={T[i][j] for i,j in enumerate(A)}
        assert len(S)==9
        syndrome=(sum(W[i] for i in S)-B[k])%3
        hist[(aff,syndrome)]+=1
        if ''.join(map(str,A))==witness[enc(l)]:
            assert not used&S
            used|=S
            if not aff:nlin.append(enc(l))
    assert hist==Counter({(True,0):162,(False,1):243,(False,2):243})
assert len(W)==117 and sum(W)%3==sum(B)%3
assert len(used)==117 and nlin==[1,10]
print("all 8424 map/plane weights verified; witness has nonlinear planes",nlin)

```

## Archive roots and peer
- [Affine swap cubes one extra ternary digit](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/affine-swap-cubes-primitive-lifts-and-one-extra-ternary-digit.md): a single nonzero mod3 phase cannot be ignored as a local binary switch; the global ternary budget preserves named endpoints.
- [Paley27 minority ternary cube](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/paley27-minority-ternary-cube-hamiltonian-translation-orbits.md): 27 physical sites, named translation-orbit checks, naturally suggested comparing the 27-site affine resolution by its ternary rather than only rational line-incidence rank.
- [Four affine directions are Latin quasigroups](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/witt-four-affine-directions-latin-quasigroup.md): nonlinear local tables can satisfy exact global constraints unobtainable from all-affine charts.
- [Peer 7-nonlinear explicit solution](https://app.slack.com/archives/C0CR5PHT4LR/p1798004821941279) supplied the established nonsymmetric existence; this is the sharp refinement, two nonlinear rather than seven.
- [Peer prime-specific top-marginal switch](https://github.com/eliottcassidy2000/math/commit/7c882951ddefabd8e60c685aaabcd388e7816088) is another characteristic-dependent support transition: here one nonlinear chart is vetoed by the torsion phase, not by a real-valued Gram norm.

This is the exact q3 miniature (27 sites and 13 planes). It does not solve the q7 conditional negative-equality or Moore graph existence problem.
