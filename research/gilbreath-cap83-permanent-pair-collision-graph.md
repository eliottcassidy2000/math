# The cap-83 row has 52 permanent pair obstructions

Take the [leading 39-site cap-83 row](https://github.com/eliottcassidy2000/math/blob/fb19bc929a48669b641ede4a73b6d555da2060a8/research/gilbreath-shift-thirty-weighted-cap83-and-exact-tail-thinning.md). The [two-site persistence criterion](https://github.com/eliottcassidy2000/abstract-structures/blob/cbcaba489fd005effb1f921999e352941baaec7f/abstract-concepts/gilbreath-one-residue-collision-outlasts-every-clean-tail.md) extends to a complete census. Of the 741 pairs, exactly **52** have nonreal survivor-count roots once all primes through 335 have been applied. This same set persists at every higher full cutoff, and after any arbitrary subset of higher primes. The other 689 pairs always have real roots at those cutoffs.

In this row the 52 pairs are exactly the pairs having an eligible shared deletion bucket at some prime above 83. Their graph is bipartite, with one connected component on 35 vertices and four isolated vertices. An exact minimum vertex cover has **14** sites: 20, 308, 2, 50, 194, 119, 104, 209, 218, 170, 257, 68, 224, 140. A disjoint matching of size 14 proves optimality. Thus the largest projection for which every pair separately has a Poisson-binomial count has **25** sites. This does not say the joint survivor count on 25 sites is Poisson-binomial, nor does it certify primes.

## Uniform proof and exact replay

Write u,v,w for the two marginals and joint survival. The discriminant of the count PGF is (u+v)^2-4w. For all q>335, every residue is distinct and disjoint from the endpoint residues. Thus the ratio 4w/(u+v)^2 is multiplied by 1-1/(q-12)^2, never increased. For any subset of those primes the product is at least 1 minus the sum over all odd integers q≥337 of 1/(q-12)^2, hence at least
```
B = 1 - 1/325^2 - 1/650.
```
The first summand and integral over the remaining decreasing lattice give the bound. The smallest ratio above 1 through cap 335 is attained by (15,308), at approximately 1.0016737017; even this times B is strictly above one. The largest ratio below one is approximately 0.9985758703. This gives exact signs without numerical root finding.

```python
from fractions import Fraction as F
from itertools import combinations
E=(0,30,62,99,137,167,215,245,275,305,335)
r=69797929287393764063439298823113
P=[q for q in range(3,336,2) if all(q%d for d in range(2,int(q**.5)+1))]
R=[x for x in range(1,335) if x not in E
   and all((r+2*x)%q for q in P if q<=83)]
assert len(R)==39
Q=[(q,{e%q for e in E}) for q in P if q>83]
B=1-F(1,325**2)-F(1,650)
bad=set()
minbad=(F(2),None)
maxgood=(F(0),None)
for x,y in combinations(R,2):
    u=v=w=F(1)
    coll=0
    for q,H in Q:
        a=q-len(H)
        X={x%q}-H
        Y={y%q}-H
        u*=1-F(len(X),a)
        v*=1-F(len(Y),a)
        w*=1-F(len(X|Y),a)
        coll+=len(X&Y)
    ratio=4*w/(u+v)**2
    assert coll<=1
    assert bool(coll)==(ratio>1)
    if ratio>1:
        assert ratio*B>1
        bad.add((x,y))
        minbad=min(minbad,(ratio,(x,y)))
    else:
        assert ratio<1
        maxgood=max(maxgood,(ratio,(x,y)))
assert len(bad)==52
assert minbad[1]==(15,308) and maxgood[1]==(2,48)
cover={20,308,2,50,194,119,104,209,218,170,257,68,224,140}
matching={(20,198),(2,183),(50,147),(68,294),(119,222),(123,224),(140,237),(159,308),(102,209),(104,207),(15,194),(105,218),(69,170),(63,257)}
assert all(x in cover or y in cover for x,y in bad)
assert matching<=bad and len({x for e in matching for x in e})==28
assert len(cover)==len(matching)==14
nbr={x:set() for x in R}
for x,y in bad:
    nbr[x].add(y); nbr[y].add(x)
color={}
sizes=[]
for x in R:
    if x in color: continue
    color[x]=0; todo=[x]
    for y in todo:
        for z in nbr[y]:
            if z not in color:
                color[z]=1-color[y]; todo.append(z)
            assert color[z]!=color[y]
    sizes.append(len(todo))
assert sorted(sizes)==[1,1,1,1,35]
```
