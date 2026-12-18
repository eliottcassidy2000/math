# An inverse split supplies its own adjacency veto

The [marked inverse-split rank debit](https://github.com/eliottcassidy2000/math/blob/723e8d0911ea9b75ffb5bebebd051ba8c41242f4/research/collatz-inverse-split-exact-rank-debit.md) bounds the number of other occupied sites a split can tolerate. The four named sites already give a stronger **local** test when both pairs are claimed to be consecutive ranked sites.

On the signed accelerated map, suppose x<y are odd sites in a band, their named odd predecessors in that band are p=(4x−s)/3 and q=(2y−s)/3, and q<p (the inverse split reverses order). Assume x>1 on the plus rail or x>5 on the minus rail. Then **the pairs (q,p) and (x,y) cannot both be rank-adjacent in any occupied set containing these sites**. No density or cycle-size assumption is needed.

Indeed p>x. If q<x, the target x already sits strictly between q and p. Otherwise q≥x gives
`y=(3q+s)/2 ≥ (3x+s)/2 > (4x−s)/3=p > x`,
so the predecessor p is strictly between x and y. The strict middle inequality is exactly x+5s>0. Its minus-rail boundary is real: at x=5 and y=7 the named predecessors reverse the very same two points, following the 3x−1 two-odd-site cycle.

## One-sided mark: a height veto even without target adjacency

Write g=y−x. The test for x to witness nonadjacency of (q,p) is precisely `2g < x+s`; the test for y to be below p is `3g < x−s`. Thus when both strict inequalities hold the open predecessor interval already contains **both** named targets. In particular the 0110 fifth-split minimum with target gap 4096 cannot give adjacent predecessors in *any* sufficiently high first band, regardless of its occupied population. If m≥8193 on the plus rail, the first test already applies at every x≥m. This strengthens the rank veto for the marked target gap; it does not invalidate the arithmetic trajectories or say that all inverse crossings are impossible.

This is why an inverse phase crossing can be legal for a pair of real trajectories and still fail to transport a **comparison edge**. The obstruction is the ordered incidences of the same four vertices, not a congruence on two independently chosen rays.

```javascript
let checked=0,twowitness=0
for(const s of [-1,1])for(let m=7;m<160;m+=2)for(let x=m;x<2*m;x+=2)for(let y=x+2;y<2*m;y+=2){
 const p=(4*x-s)/3,q=(2*y-s)/3,g=y-x
 if(p%2!==1||q%2!==1||!(m<=q&&q<p&&p<2*m))continue
 const w=q<x?x:p
 if(q<x ? !(q<w&&w<p) : !(x<w&&w<y))throw Error([s,m,x,y,p,q])
 if((2*g<x+s)!==(q<x))throw Error('x cutoff')
 if((3*g<x-s)!==(y<p))throw Error('y cutoff')
 if(q<x&&y<p)twowitness++;
 checked++
}
return {checked,twowitness}
```
