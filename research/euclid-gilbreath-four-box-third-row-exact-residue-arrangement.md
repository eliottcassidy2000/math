# Gilbreath: exact four-box third-row upper bound by a constant-size residue arrangement

This strengthens [Cauchy's exact three-box, two-row hull](https://github.com/eliottcassidy2000/math/blob/03bfc0bc58c787c3f0290bd909f29e0a34424874/research/cauchy-gilbreath-exact-two-row-triple-parity-image-holes.md) and the [704-gap selected wheel-splice bound](https://github.com/eliottcassidy2000/math/blob/39d0540ebfc8672cfdd7e9747c0b921dbb55ad05/research/euclid-gilbreath-131-wheel-two-step-correlation-704-gap-splice.md). For any four nonempty finite step-two integer boxes, the exact maximum of the third absolute difference is obtained by constant-size arithmetic, regardless of box widths. This is local relaxation mathematics; unbounded true-prime adjacency remains open.

## Eliminate the outer variables exactly

Let A,B,C,D be independent parity intervals, with a,b,c,d their chosen entries, and x=|a−b|, y=|b−c|, z=|c−d|. Then H=||x−y|−|y−z||. For interval I use m_I(v)=min_{i∈I}|i−v| and M_I(v)=max_{i∈I}|i−v|, with Cauchy's constant-time parity formulas. Fix b,c. The directional objective |x−y|−|y−z| maximized over a,d is exactly

```
F(b,c)=max(M_A(b)−|b−c|, |b−c|−m_A(b))
       −min(m_D(b),m_D(2c−b)).
```

The first term maximizes absolute distance to y over attainable x, whose extrema are m_A and M_A. The second follows by ||c−d|−|c−b||=min(|d−b|,|d−(2c−b)|), then minimizing over d. The true maximum H is the larger of max F over b∈B,c∈C and its reversed-box analog. Crucially the *same* b,c are retained in every primitive expression.

## Constant-size lattice arrangement

Fix b. Put ε=(d_min−b) mod2. The only c-dependent primitives come from |b−c| and m_D(2c−b)=max(ε,d_min−2c+b,2c−b−d_max). Expand the two maxima/minima in F as the maximum of four expressions (choose either term of the first max and either term of the second min). Each expression is affine between the breakpoints

```
c=b, (b+d_min−ε)/2, (b+d_max+ε)/2.
```

Hence the best c in its step-two interval is an endpoint, or one of the two parity-grid neighbors of a listed breakpoint. It is essential to use grid neighbors instead of a real polytope vertex. Now fix b mod4, writing b=r+4t, and ε constant on that residue. Each candidate c is exactly a function c=s t+h of integer t with slope s∈{0,2,4} and integer intercept h: rounding the breakpoint to the prescribed parity commutes with t increments. Restrict t to its interval ensuring both b,c legal. On that interval F is built from finitely many affine primitives with integer slopes, taking max/min and differences. Their pairwise intersections (more than needed, but sufficient), plus interval endpoints, contain every breakpoint. Evaluate floor and ceil of each intersection in that t interval. Between intersections F is affine, so no better integer t is omitted. Repeat for two residue classes and both directions. Every evaluated (b,c) is physical and the preceding eliminations attain exact endpoint maxima/minima. This proves the upper bound is sharp on the independent parity box model.

In exhaustive 0..6 endpoint boxes (16 choices per box), 3,802 ordered quadruples strictly improve the bound obtained by intersecting (i) Cauchy's two-row upper induced from first-row independent boxes with (ii) the difference of the two exact two-row marginal hulls. Example:

```
A=B={0}, C=[1,3]_2, D=[2,4]_2.
first difference boxes = {0}, [1,3]_2, [1,3]_2.
second difference marginal boxes = [1,3]_2, [0,2]_2.
both prior screens permit 3; exact third difference is always 1.
```

This makes a previously orange-permitted cell certifiably binary. A further full selected-rank screen is needed before claiming improvement of the 704-gap global certificate.

## Replay

Runs in JS using exact small integer arithmetic (the arithmetic proof is unbounded; for very large endpoint values use rational/integer types rather than floating-point quotient rounding).

```js
const minD=(a,b,y)=>Math.max((a^y)&1,a-y,y-b);
const maxD=(a,b,y)=>Math.max(b-y,y-a);
function directional(A,B,C,D){
 const [a,Ahi]=A,[b,Bhi]=B,[c,Chi]=C,[d,Dhi]=D;
 let best=-Infinity;
 for(let r=b%2;r<4;r+=2){
  let L=Math.ceil((b-r)/4),U=Math.floor((Bhi-r)/4);if(L>U)continue;
  let ep=(d^r)&1;
  let fun=[[0,c],[0,Chi]];
  for(let [s,h] of [[4,r],[2,(r+d-ep)/2],[2,(r+Dhi+ep)/2]]){
   let q=c+2*Math.floor((h-c)/2);fun.push([s,q],[s,q+2])
  }
  for(let [s,h] of fun){
   let l=L,u=U;
   if(!s){if(h<c||h>Chi)continue}else{l=Math.max(l,Math.ceil((c-h)/s));u=Math.min(u,Math.floor((Chi-h)/s))}
   if(l>u)continue;
   let X=[[-4,Ahi-r],[4,r-a],[0,(a^r)&1],[-4,a-r],[4,r-Ahi],[4-s,r-h],[s-4,h-r],[0,ep],[-4,d-r],[4,r-Dhi],[4-2*s,d+r-2*h],[2*s-4,2*h-r-Dhi]];
   let cand=new Set([l,u]);for(let i=0;i<X.length;i++)for(let j=0;j<i;j++){let [m,v]=X[i],[n,w]=X[j];if(m===n)continue;let z=(w-v)/(m-n);for(let t of [Math.floor(z),Math.ceil(z)])if(t>=l&&t<=u)cand.add(t)}
   for(let t of cand){let x=r+4*t,y=h+s*t,Y=Math.abs(x-y);let v=Math.max(maxD(a,Ahi,x)-Y,Y-minD(a,Ahi,x))-Math.min(minD(d,Dhi,x),minD(d,Dhi,2*y-x));best=Math.max(best,v)}
  }
 }
 return best
}
function exact(A,B,C,D){return Math.max(directional(A,B,C,D),directional(D,C,B,A))}
function brute(A,B,C,D){let U=0;for(let a=A[0];a<=A[1];a+=2)for(let b=B[0];b<=B[1];b+=2)for(let c=C[0];c<=C[1];c+=2)for(let d=D[0];d<=D[1];d+=2){let x=Math.abs(a-b),y=Math.abs(b-c),z=Math.abs(c-d);U=Math.max(U,Math.abs(Math.abs(x-y)-Math.abs(y-z)))}return U}
let I=[];for(let a=0;a<=4;a++)for(let b=a;b<=4;b+=2)I.push([a,b]);let n=0;
for(let A of I)for(let B of I)for(let C of I)for(let D of I){if(brute(A,B,C,D)!==exact(A,B,C,D))throw Error("small");n++}
let seed=1;function rnd(n){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed%n}
for(let i=0;i<10000;i++){let Q=Array.from({length:4},()=>{let a=rnd(100);return[a,a+2*rnd(10)]});if(brute(...Q)!==exact(...Q))throw Error("random");n++}
if(n!==16561)throw Error("count")
```

## Archive mechanism crosswalk

- [March S17b achievable tournament cycle-configuration polytope](https://github.com/eliottcassidy2000/math/blob/223a79e08677127a0e9d774a9fa4b520699a5a88/05-knowledge/results/gap_ocr_unification.out): H=21 can lie inside the score-class hull yet be absent. Here separately attained row marginals permit an impossible third-row maximum; the exact four-box projection retains the common variables.
- [June S75b three-gap/Stern–Brocot kernel experiments](https://github.com/eliottcassidy2000/math/blob/fec059f3ddb1a1bb0da150dbe996cb25400e91f5/05-knowledge/results/lrc_kernel_threegap_recursion_macmini_S75.out): archival finite breakpoint arithmetic suggests searching intersections rather than every lattice point. The present arrangement proof is exact for arbitrary four boxes; no general Farey kernel claim imported.
- [September strict multiplicand graph deleted-diagonal reflection](https://github.com/eliottcassidy2000/math/blob/468ef9c98455c77ba86b96db3a3fee36d107cffa/05-knowledge/results/collatz_mod6_20260922_lead_reflection2.md): strict x<y versus coincident diagonal changes available sources. Here parity offset at each reflected diagonal must remain named before optimizing, so a real continuous extremum cannot automatically become an attainable integer state.

Weil's [ramified four-state digit optimization](https://github.com/eliottcassidy2000/absolute-shtuka/blob/c3bdb18cbf4d0adc735475d2867c0020751e2116/research/weil-project03-four-state-ordinary-wild-jet-ramification-dp.md) similarly reduces intervals of legal digit choices to a small set of forcing states, while the present problem uses two central values and their mod-four chart. This is not a transfer of his global arithmetic claims.

Next use this sharp third-row projection (or a cheap direct bounded-width enumeration) as a selectively activated bound in the existing wheel-splice propagation, and retain more than boxes at persistent bottlenecks.
