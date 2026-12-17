# When span is the objective, the two windows should not share a gap

Keep the [first-drop controls](https://github.com/eliottcassidy2000/math/blob/b8835b2c61c7abe72df8f286bdd5b48c7ef6bc78/research/gilbreath-maximal-overlap-sharp-admissible-span-constant.md): positive five-gap windows, equal first two and last half-gaps and equal sums, same top row mod q=2^s, identical full triangles of valuations, and distinct first strict drops to positive values at depths ≥2. Keep joint prime-tuple admissibility. But allow **any physical separation of the starts**, instead of maximizing overlap first. For every s≥12 the exact minimum physical span is **4q+2K_s**, where
```
s mod 12 :  0  1  2  3  4  5  6  7  8  9 10 11
K_s      : 35 26 32 26 34 26 34 26 34 26 34 26
```
At residues 0 and 2 the cheapest windows have distinct adjacent boundary primes, with one bridging gap. At every other residue they meet at one prime. **No minimizer reuses a gap.** This is the opposite decision from maximizing the shared-gap count. It concerns admissible patterns, not their consecutive-prime occurrence.

## Exact finite reduction

With the common marks, write the two half-gap rows in one order as
`(a,b,q+x,y,e)` and `(a,b,x,q+y,e)`, where b≥2a and x,y≥1. This loses no contender of half-span ≤2q+35: the two changing positions differ by a nonzero multiple of q. They are disjoint physical positions on the two windows for all start separations at least three (the earlier of the four may also be an endpoint of the other window), and the two larger entries alone have total ≥4q+2 if the transfer is at least 2q. Zero transfer gives identical tapes.

Separation one and two are excluded by the [positive-drop overlap ceiling](https://github.com/eliottcassidy2000/math/blob/4aae3828dd828b30e397e149210be68c5b35006b/research/gilbreath-maximal-overlap-five-gap-first-drop-controls.md). At separation three use the previously proved period-12 optimum. At separation four, e=a and the two tapes share that gap, so the half-span excess is `2(a+b+x+y+e)−a`. At separation five it is `2(a+b+x+y+e)`. Beyond five, both windows are disjoint from one another. One can replace all intermediate gaps by their sum g≥1 without changing either window, their span, or either control. Removing prime sites preserves admissibility. Thus for minimum span one may use one bridge and excess `2(a+b+x+y+e)+g`. In every case both temporal orders are checked.

Checking excess ≤35 proves sufficiency of that cap in every phase. The absolute-comparison and valuation tests stabilize at q≥4096 by the same affine-constant argument as the [maximal overlap proof](https://github.com/eliottcassidy2000/math/blob/b8835b2c61c7abe72df8f286bdd5b48c7ef6bc78/research/gilbreath-maximal-overlap-sharp-admissible-span-constant.md). At most twelve prime sites are included, so only 2,3,5,7,11 enter, with raw exponent period lcm(2,4,3,10)=60. The exact minimum compresses to period 12, but the separation choice is a result of the count, not an input.

The proof uses the [least common shared span test](https://github.com/eliottcassidy2000/math/blob/d4f802fce6fa84191e75a085772203577752685c/research/gilbreath-physically-marked-starts-primorial-exponent.md), [joint-support cost versus reusable local shapes](https://github.com/eliottcassidy2000/math/blob/ef1b627513fbd9228a67a4105f2ef86400e165f2/research/erdos600-order62-size31-closed-reference-shape-and-matching-cap.md), and the [exact gluing cut rule](https://github.com/eliottcassidy2000/math/blob/e518e2d3695a0e7a28d5a9e6c66d6a6e14f8a660/research/lonely-runner-fixed-sixteenth-physical-primitive-bank-no-unit-minor.md). The number of shared names should not be substituted for physical span.

```js
const q=4096,cap=35;
function T(x){let A=[x];while(x.length>1){x=x.slice(1).map((y,i)=>Math.abs(y-x[i]));A.push(x)}return A;}
function v(x){if(!x)return Infinity;let k=0;while(x%2===0){k++;x/=2;}return k;}
function drop(A){return A.findIndex((r,i)=>i>0&&r[0]<A[i-1][0]);}
const opts=[];
function add(s,C,w){
 if(C>cap)return;
 let P=[[0,0]];
 for(const [u,v] of w){const [j,k]=P.at(-1);P.push([j+u,k+v]);}
 opts.push([s,C,P]);
}
for(let a=1;a<=cap;a++)for(let b=2*a;b<=cap;b++)
for(let x=1;2*(a+b+x+2)-a<=cap;x++)
for(let y=1;2*(a+b+x+y+1)-a<=cap;y++)
for(let e=1;2*(a+b+x+y+e)-a<=cap;e++){
 const C=2*(a+b+x+y+e);
 const A=T([a,b,q+x,y,e]),B=T([a,b,x,q+y,e]),j=drop(A),k=drop(B);
 if(j<2||k<2||j===k||!A[j][0]||!B[k][0])continue;
 if(A.some((r,i)=>r.some((h,l)=>v(h)!==v(B[i][l]))))continue;
 const X=[[0,a],[0,b],[1,x],[0,y],[0,e]],Y=[[0,a],[0,b],[0,x],[1,y],[0,e]];
 for(const [E,F] of [[X,Y],[Y,X]]){
  if(e===a)add(4,C-a,[...E,...F.slice(1)]);
  add(5,C,[...E,...F]);
  for(let g=1;C+g<=cap;g++)add(6,C+g,[...E,[0,g],...F]);
 }
}
const old=[40,35,57,39,40,30,57,39,40,30,57,39];
const want=[35,26,32,26,34,26,34,26,34,26,34,26];
function pow(s,p){let x=1;while(s--)x=2*x%p;return x;}
for(let s=0;s<60;s++){
 const f=s%12,best=[old[f],Infinity,Infinity,Infinity];
 for(const [t,C,P] of opts){
  if(C>=best[t-3])continue;
  if([3,5,7,11].some(p=>p<=P.length&&new Set(P.map(([a,b])=>(a*pow(s,p)+b)%p)).size===p))continue;
  best[t-3]=C;
 }
 const j=f===0||f===2?3:2;
 if(best[j]!==want[f]||best.some((x,i)=>i!==j&&x<=want[f]))throw Error([s,best]);
}
```
