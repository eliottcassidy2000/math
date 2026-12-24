# Exact selection price for predecessor-selected runner windows

The [seven-wall Hunter floor](https://github.com/eliottcassidy2000/each-problem/commit/7fdb538dd8373588ff44043a0cd101d8195ed350) guarantees positive global safe mass but not that predecessor-selected windows are typical. The [Collatz selected-bank quantile construction](https://github.com/eliottcassidy2000/math/blob/a3b889ad242578e51870dc6ba757477d54ee5ce6/research/ramanujan-collatz-exact-selected-area-quantile-capacity.md) transfers literally as a **lower** rather than upper quantile here.

Let U be the periodic safe set of a fixed finite speed board, d=μ(U), and Z_L(t)=μ(U∩[t,t+L])/L, counting through the periodic lift. If a predecessor selects a set of window starts of measure p, the smallest possible conditional mean of Z_L is exactly the average of its bottom p quantile. More generally this is true for a weighted selector of total weight p and weights in [0,1]. Exchange any selected mass at a higher level with unselected lower mass; the level-set threshold minimizes the integral (allow partial selection on its atoms). Thus if the predecessor mass exceeds μ{Z_L≤a}, at least one predecessor window has actual safe density >a.

## Exact rational computation, without sampling

Write the safe set as finitely many rational intervals. Breakpoints of Z_L occur only at safe endpoints and their translations by −L. On the open pieces Z_L'=(1_U(t+L)−1_U(t))/L, taking values −1/L,0,1/L. A constant piece contributes an atom of weight its length; a sloped piece contributes uniform density L over its output interval. Sweep all output interval endpoints and atoms. Integrating the lowest p mass uses linear/quadratic rational expressions, so all threshold means and zero-mass survival tests are exact. This is a finite physical window result; it doesn't infer the predecessor mass or intersection structure from the unconditional Hunter bound.

For example, at speeds 7,...,13 and tolerance 1/14, global safe mass is 1488742/5045040 ≈0.29509. The worst conditional means are:
| Window L | predecessor p | exact minimum conditional mean |
|---|---:|---:|
|1/14|1/2|6078709709/46378332000 ≈ 0.13107|
|1/14|1/4|414730081/6183777600 ≈ 0.06707|
|1/7|1/2|46446509/240926400 ≈ 0.19278|

At L=1/14 the zero-window mass is exactly 166320/5045040=3/91; a selector of no greater mass can choose only empty windows. At L=1/7 no positive-measure zero-window atom exists. These are sharp at the listed board, not uniform over the ratio-13 family. The bound gives the best possible measure-only extraction price for that physical board.

## Two analytic quick bounds
Without constructing the whole distribution, let σ²=Σ_(k≠0)|fhat(k)|² sinc²(πkL) for f=1_U. This is exactly Var(Z_L) by convolution and Parseval. For any selector with weight w∈[0,1], E w=p, Cauchy–Schwarz gives
 E[Z_L|selected] ≥ d−σ sqrt((1−p)/p).
The selected mean is also ≥max(0,(d+p−1)/p). For an integer speed board of common gcd g, f has period 1/g. Writing gL as integer plus fractional part and applying the trivial sharp intersection bound to the remaining fractional period gives the pointwise error |Z_L−d|≤d(1−d)/(gL). Consequently windows much longer than the physical period cannot be selected to be anomalously thin, irrespective of predecessor shape.

Cross-topic: [full-period pair overlap](https://github.com/eliottcassidy2000/math/commit/d1bb179b0e81ff74026695ee84573ad1973f2d9b) controls global rather than selected mass; [close-pair positional crumbs](https://github.com/eliottcassidy2000/math/commit/76633e417cdaece9bcbe6bcf99b135f1c027d962) retains the actual clipped safe intervals; [adaptive unit information](https://github.com/eliottcassidy2000/math/commit/75a89647f85171dc05e565d73a74481624465c6c) prices what a selecting observer can gain. The next global-glue test is a certified lower predecessor mass compared to the actual next-block lower quantile, not a mean alone.

## Replay
The input geometry uses an integral common denominator; the output-area integration uses exact BigInts.
```js
const gcd=(a,b)=>b?gcd(b,a%b):a,lcm=(a,b)=>a/gcd(a,b)*b;
function windows(W,lDen,pDen){let D=W.reduce((s,w)=>lcm(s,14*w),lDen),L=D/lDen;
let e=new Set([0,D]);for(let w of W)for(let i=0;i<w;i++){e.add((14*i+1)*D/(14*w));e.add((14*i+13)*D/(14*w))}
let C=[...e].sort((a,b)=>a-b),U=[];
for(let i=0;i<C.length-1;i++){let a=C[i],b=C[i+1];if(W.every(w=>{let x=(w*(a+b))%(2*D);return 14*x>=2*D&&14*(2*D-x)>=2*D;}))U.push([a,b]);}
const mass=U.reduce((s,[a,b])=>s+b-a,0);
function V(t){let z=0;for(let [a,b] of U)for(let k of [0,D])z+=Math.max(0,Math.min(t+L,b+k)-Math.max(t,a+k));return z}
let cuts=[...new Set([0,D,...U.flat(),...U.flat().map(t=>(t-L+D)%D)])].sort((a,b)=>a-b);
let atom=new Map(),ranges=[];
for(let i=0;i<cuts.length-1;i++){let x=cuts[i],y=cuts[i+1],a=V(x),b=V(y);if(a===b)atom.set(a,(atom.get(a)||0)+y-x);else{if(Math.abs(a-b)!==y-x)throw Error("slope");ranges.push([Math.min(a,b),Math.max(a,b)])}}
let nodes=[...new Set([...atom.keys(),...ranges.flat()])].sort((a,b)=>a-b),need=BigInt(D/pDen),area2=0n,den=1n;
for(let i=0;i<nodes.length;i++){let a=BigInt(nodes[i]),q=BigInt(atom.get(nodes[i])||0);if(q>need)q=need;area2+=2n*q*a;need-=q;if(!need)break;if(i+1===nodes.length)break;let b=BigInt(nodes[i+1]),k=BigInt(ranges.filter(([x,y])=>x<=Number(a)&&y>=Number(b)).length);if(!k)continue;let cap=k*(b-a);if(need<=cap){area2=k*(area2+2n*a*need)+need*need;den=k;need=0n;break}area2+=k*(b*b-a*a);need-=cap;}
if(need)throw Error("uncovered");
let denom=den*2n*BigInt(L)*BigInt(D/pDen),g=gcd(area2,denom);return {W,D,L,mass, pDen, min:[String(area2/g),String(denom/g)],zero:atom.get(0)||0,segments:cuts.length-1};}
const R=[windows([7,8,9,10,11,12,13],14,2),windows([7,8,9,10,11,12,13],14,4),windows([7,8,9,10,11,12,13],7,2)];if(String(R.map(x=>x.min))!=='6078709709,46378332000,414730081,6183777600,46446509,240926400')throw Error('quantile');
```
