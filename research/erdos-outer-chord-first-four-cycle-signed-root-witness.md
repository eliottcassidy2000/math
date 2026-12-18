# Four-cycles in the strict outer chord cap first appear at radius 61,954

**FINITE-EXACT** first radius and **PROVED** infinite primitive family. The outer cap here keeps a square-sum edge x–y if x,y>0 are distinct, x²+y²≤R², and x+y>R, with R integral. This is the [actual radius-tip chord](https://github.com/eliottcassidy2000/math/blob/a14b29e538ad8ae032f4e13a2599441c34cb1613/research/heraclitus-radius-tip-chord-gauss-cap-square-jumps-chan-pak.md), not the rounded octant chord. It is also not the determinant-one Farey edge graph, whose [hexagonal cycle law](https://github.com/eliottcassidy2000/math/blob/8f3de929d5858884ebc53bf3f6e3b911e4806abe/research/hexagonal-farey-square-sum-hexagon-cycle-law.md) excludes length four outright.

At radius **61,954** a witness is the closed walk
```
32364, 29637, 43804, 43812, 32364.
```
Its edge roots in order are 249,271,296,276. Alternating the squares gives zero as required by the [integral loop law](https://github.com/eliottcassidy2000/math/blob/6884e4864887d3d0a2dcb5407edd2ccd1fed5bca/research/square-sum-even-loop-integral-label-lattice.md); alternating the roots gives −2. Thus the first four-cycle already carries the smallest possible nonzero signed-root defect, even though the vertex transport is the identity. No claim is made about the first six-cycle or the first root defect of arbitrary length.

## Exact search without scanning radius-sized boards

For a simple four-cycle let its successive edge sums be A,B,C,D. Then A+C=B+D, and for a given x the vertices have to be
```
x, A−x, B−A+x, D−x.
```
Adjacent labels cannot repeat, since that repeats a vertex. Conversely any different opposite-root pairs with equal sums of squares have a nonzero alternating root sum: if they also had equal root sums their products would agree and they would be the same pair. Opposite repeats within one pair are allowed and are included in the replay.

If a cycle occurs by radius 61,954, each root is at most 296 because each sum is at most sqrt(2)R. Group opposite pairs by equal square-total and test both relative orientations. Positivity leaves an integer interval for x. On it minimize the maximum of the four squared edge radii. It is a convex function (a maximum of quadratics), so adjacent comparisons find an integer minimizer. Distinctness removes at most four inputs: each pair of vertices with opposite slopes excludes at most one x, and same-slope vertices never agree because adjacent sums differ. Hence the minimizer on the remaining inputs is within four integers of the unconstrained one. The least integral radius is the ceiling of the square root of this maximum, subject to its being strictly less than all four edge sums. The replay excludes all smaller radii without testing every board or every x.

## Infinitely many primitive signed-root witnesses

Let b≥101, T=101b+5100, and a=b+101. Take the opposite root pairs (T−a,T+a) and (T+1−b,T+1+b). Since a²−b²=2T+1, their square totals agree and their root totals differ by two. All roots lie between 0.98T and 1.02T. Set x within four integers of floor(T²/2), avoid the four possible non-distinct choices, and use the displayed vertex formula. The vertices lie between 0.41T² and 0.59T², so each edge radius is below 0.84T², while all four sums are above 0.96T². The integer radius floor(0.9T²) therefore keeps the full cycle. Any common divisor of the four roots divides both 102 and 100 (differences between the salient roots); all roots are odd. Thus the roots, and therefore the four vertices, have gcd one. This is an infinite primitive construction, not a scaled copy of the first witness.

```js
const R=61954,K=296,M=new Map();
if(K**4>2*R*R||(K+1)**4<=2*R*R)throw Error("root cutoff");
for(let a=2;a<=K;a++)for(let c=a;c<=K;c++){
 const s=a*a+c*c,t=M.get(s)??[];t.push([a,c]);M.set(s,t);
}
let best=Infinity,witness=null;
for(const pairs of M.values())for(let i=0;i<pairs.length;i++)for(let j=i+1;j<pairs.length;j++){
 const [a,c]=pairs[i],[b,d]=pairs[j],v=[a,b,c,d].map(x=>x*x);
 if(Math.max(...v)**2>2*(Math.min(...v)-1)**2)continue;
 for(const [A,B,C,D] of [v,[v[0],v[3],v[2],v[1]]]){
  let L=Math.max(1,A-B+1),U=Math.min(A-1,D-1);if(L>U)continue;
  const V=x=>[x,A-x,B-A+x,D-x];
  const f=x=>{const z=V(x);return Math.max(...z.map((t,i)=>t*t+z[(i+1)%4]**2));};
  let l=L,u=U;while(l<u){const m=Math.floor((l+u)/2);if(f(m)<=f(m+1))u=m;else l=m+1;}
  for(let x=Math.max(l-4,L);x<=Math.min(l+4,U);x++){
   const z=V(x);if(new Set(z).size<4)continue;
   const rad=Math.ceil(Math.sqrt(f(x)));
   if(rad>=Math.min(A,B,C,D)||rad>=best)continue;
   best=rad;witness=z;
  }
 }
}
if(best!==61954||witness.join()!=="32364,29637,43804,43812")throw Error("cap threshold");
```
