# Synchronized eight-owner packets: full escape component and exact phase mass

For the synchronized packet [Rotation 266](https://github.com/eliottcassidy2000/each-problem/commit/cf7557a6af5a092d5efdbe5d598437e8c25098ce), w_i=A+42i (0<=i<=7), A=1 mod 7, the phase variable x labels seven physical sheets (x+k)/7. Unit exception tokens are -round(w_i x) mod 7 (an owner at exact half-integer blocks nothing). They block all sheets iff all seven residues are hit. The unlimited wall count is real, but wall count is not phase measure.

## A complete opposite longest component, for every A

Keep the exact core P={1,2,3,4,L}, L=360360, from the counterexample. Define
```
J*=[1/6+1/(14L), 1/6+13/(14L)].
```
The first four core runners are safe here (at x=1/6 their distances are 1/6,1/3,1/2,1/3, and the largest perturbation is <4/L). As L is divisible by 6, this is a complete maximal component of the L-runner safe set, hence also a complete component of the core-safe set. Its length 6/(7L) is the largest possible.

For x=1/6+s in J*, w_i x=Ax+7i+42is. Modulo the sheet count 7 the rounded positions are therefore round(Ax+42is), with their underlying real range of width at most 294*13/(14L)=273/L<1. At most two consecutive integer rounding buckets occur (half-integer exclusions can only reduce this). Consequently **at least five of the seven sheets are free at every x of J***, independently of A. This gives an entire longest escape component, not just an isolated rational witness, in exactly the counterexample family. The universal LRC problem is not resolved.

More generally for p+1 owners A+p(p-1)i (A=1 mod p), if ||(p-1)x||<(p-2)/p^2 then the p+1 rounded positions modulo p can be read from one real progression of width <p-2, and so hit at most p-1 integer buckets. Thus these deterministic unblocked strips have total measure 2(p-2)/p^2 on x in [0,1]. The full blocking region cannot contain a connected interval longer than (1-2(p-2)/p^2)/(p-1), which is 13/98 at p=7. This uniform phase-length cap contrasts with the unbounded wall count.

## Exact averaged blocking mass

Write d=p(p-1)x mod p and y=Ax mod 1. Adding the discarded integers rotates all sheet tokens simultaneously. Except for a finite set of half-integer walls, the blocking indicator is
```
B_p(d,y)=1{ {round(y+i d) mod p : 0<=i<=p} = Z/p }.
f_p(d)=integral_0^1 B_p(d,y) dy.
```
For any fixed d, sort the walls y=1/2-id mod 1 and test one midpoint of each consecutive pair. This gives f exactly. Order changes only when d=(m-n)/(i-j) or d=(m+1/2)/i, all on the rational grid of denominator D=2 lcm(1,...,p). On each grid cell f is affine: both the active residue mask and the identity of its endpoints are constant. Therefore midpoint quadrature is exact, not numerical approximation.

For p=3,5,7, the resulting full d-average is respectively 5/9, 9/25, 397/1470. For p=7, about 27.0068% of unrestricted total phase is blocked in the A→∞ limit, even though some sharp intervals have unbounded wall counts and are 100% blocked. The midpoint replay also reports the proportions of grid cells with positive or full average. Full average here means the entire open cell has blocking almost everywhere in y.

To justify physical averaging on any fixed finite interval union I in [0,1], partition into full 1/A cells and endpoint fragments. On a full cell, y=Ax mod 1 is uniformly scanned, while d differs by at most p(p-1)/A (work modulo p). The rounding mask can change only when one of the p+1 positions is within i p(p-1)/A of a half-integer, with total y-measure at most 2p(p-1) sum_i i/A. Comparing both the actual scan and averaged f to the frozen left endpoint gives error O(p^4/A) on all full cells, plus O(number of intervals/A) for the endpoints. Thus the physical phase length converges to the integral of f_p(p(p-1)x mod p) on I. The global integral over [0,1] equals its full d-average by uniform covering. Conditional core-safe mass can be computed by restricting I; no independence of core and runner bank is assumed.

## Exact replay (scaled integer arithmetic)

```js
const f=(p)=>{let D=1;const gcd=(a,b)=>b?gcd(b,a%b):a;for(let i=1;i<=p;i++)D=D*i/gcd(D,i);D*=2;let Q=2*D,sum=0,nonzero=0,full=0,max=0;let sample=[];for(let k=0;k<p*D;k++){let d=2*k+1,ends=[0,Q];for(let i=0;i<=p;i++){let w=((Q/2-i*d)%Q+Q)%Q;if(w>0&&w<Q)ends.push(w)}ends=[...new Set(ends)].sort((a,b)=>a-b);let f=0;for(let j=1;j<ends.length;j++){let yy=ends[j]+ends[j-1];let seen=0;for(let i=0;i<=p;i++){let v=Math.floor((yy+2*i*d+Q)/(2*Q))%p;seen|=1<<v;}if(seen===(1<<p)-1)f+=ends[j]-ends[j-1]}sum+=f;if(f)nonzero++;if(f===Q)full++;max=Math.max(max,f);if(k%(D/2)===0)sample.push([k/D,f/Q]);}let den=p*D*Q,g=gcd(sum,den);return {p,D,sum,den,ratio:[sum/g,den/g],decimal:sum/den,support:nonzero/(p*D),full:full/(p*D),sample}};
for(let p of [3,5,7])console.log(f(p));
```
[March archive near-equal denominator bands](https://github.com/eliottcassidy2000/math/commit/04aecb17f19675d4dcad7762941213d520d3d949) suggests freezing the slow difference coordinate rather than the rapidly moving common phase. [Largest-anchor contact compiler](https://github.com/eliottcassidy2000/math/commit/0f445ed0a93ce715d9e39c691480d66e12c2ba7d) gives the adjacent named interval-mask mechanism. The old paired staircase moduli [source](https://github.com/eliottcassidy2000/math/commit/1038f495ca33ed0db1723e4d891c3cbdbbc130fd) retain duplicates differently from the unordered bucket histogram. This is an exact arithmetic translation for this family, not a universal Lonely Runner proof.
