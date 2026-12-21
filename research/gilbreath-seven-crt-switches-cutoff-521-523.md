# Fixed background and seven variable CRT phases: cutoffs 521 and 523

Improves the [617/631 shared-background certificates](https://github.com/eliottcassidy2000/math/blob/6b7941aa79c9b2fd8015bcce782e7843a7617aae/research/gilbreath-seven-crt-switches-shared-background.md), preserving their stronger constraint (only seven prime phases may vary). The [479 result](https://github.com/eliottcassidy2000/math/blob/77e7546098cd472634d38cf6fb47d4de83f0a3ce/research/gilbreath-seven-switch-sharp-small-wheel-guard-budget.md) allows more variable phases; these bounds are for different constraints.

It is enough for the two switch sites to have unique residues among the 23 possible marked sites at their own assigned prime. The other marked sites need not be distinct at that prime. This relaxation and favorable greedy ties give the following exact certificates. Each pair (p,r) denotes the common half-offset class r killed at p. The ordered list ps consists of switch primes. Prime 2 forces an odd start.
```python
from math import isqrt
C=[{"a":27,"best":521,"ps":[43,181,223,163,139,199,113],"phases":[[3,1],[5,1],[7,2],[11,10],[13,11],[17,7],[19,17],[23,14],[29,24],[31,7],[37,8],[41,21],[47,12],[53,42],[59,57],[61,7],[67,42],[71,36],[73,13],[79,11],[83,29],[89,33],[97,77],[101,3],[103,7],[107,48],[109,39],[127,99],[131,84],[137,47],[149,76],[151,136],[157,123],[167,1],[173,18],[179,5],[191,125],[193,80],[197,74],[211,88],[227,15],[229,173],[233,6],[239,165],[241,117],[251,182],[257,100],[263,192],[269,20],[271,112],[277,88],[281,58],[283,257],[293,113],[307,272],[311,204],[313,260],[317,108],[331,309],[337,55],[347,333],[349,179],[353,1],[359,35],[367,137],[373,189],[379,147],[383,222],[389,156],[397,253],[401,138],[409,332],[419,344],[421,203],[431,423],[433,235],[439,158],[443,350],[449,270],[457,209],[461,51],[463,399],[467,269],[479,134],[487,22],[491,192],[499,218],[503,467],[509,129],[521,108]]},{"a":39,"best":523,"ps":[163,227,241,233,211,157,191],"phases":[[3,1],[5,3],[7,2],[11,5],[13,12],[17,2],[19,5],[23,4],[29,1],[31,26],[37,18],[41,9],[43,41],[47,45],[53,21],[59,51],[61,19],[67,35],[71,24],[73,2],[79,14],[83,64],[89,4],[97,28],[101,29],[103,20],[107,50],[109,88],[113,87],[127,89],[131,6],[137,24],[139,99],[149,30],[151,115],[167,54],[173,69],[179,17],[181,32],[193,111],[197,82],[199,15],[223,42],[229,112],[239,31],[251,164],[257,174],[263,245],[269,11],[271,140],[277,88],[281,201],[283,131],[293,19],[307,148],[311,58],[313,134],[317,300],[331,209],[337,224],[347,297],[349,239],[353,267],[359,31],[367,321],[373,101],[379,152],[383,284],[389,281],[397,163],[401,386],[409,362],[419,285],[421,185],[431,165],[433,120],[439,56],[443,260],[449,3],[457,215],[461,189],[463,227],[467,344],[479,273],[487,384],[491,96],[499,47],[503,356],[509,122],[521,167],[523,162]]}]
def prime(p):
    return p>1 and all(p % t for t in range(2,isqrt(p)+1))
for c in C:
    a=c["a"]; ps=c["ps"]; common=c["phases"]
    D=735+a
    pairs=[(105*j+a,105*(j+1)-a) for j in range(7)]
    U={D,*range(0,736,105),*(x for s in pairs for x in s)}
    PP=ps+[p for p,r in common]
    assert len(PP)==len(set(PP)) and max(PP)==c["best"] and all(map(prime,PP))
    W=set(range(D+1))-U
    for p,r in common:
        assert 0<=r<p and all(x%p!=r for x in U)
        W={x for x in W if x%p!=r}
    assert not W
    for p,sites in zip(ps,pairs):
        for x in sites:
            assert sum(y%p==x%p for y in U)==1
```
CRT joins the verified classes exactly as before. Any extra admissibility-only class above the cutoff can also be shared. These are composite-cover upper bounds, not optimality or primality claims.
