# Exact component count in a separable sector of Hilbert 16

December 12, 2026. The general problem asks whether a real smooth projective quintic surface can have more than 23 connected components. This note solves a restricted geometric sector exactly: a smooth quintic separable in one affine chart has at most **nine** components, sharply. The same proof gives a level-by-level formula and a sharp bound of **1+d^n** for degree 2d+1 in projective n-space, n≥2. This does not exclude 24 or 25 for general quintics. For the classical benchmark see [Orevkov's 23-component construction](https://www.math.univ-toulouse.fr/~orevkov/q23.pdf) and [Kharlamov's survey](https://arxiv.org/abs/math/0502127).

## Pair the escape marks on each line

Write the affine equation as F(x)=sum_i f_i(x_i)=t for n univariate polynomials of common odd degree 2d+1. Reverse coordinates, where needed, to make all leading coefficients positive. First take generic extrema with distinct heights and avoid sums of extremal heights.

As the level rises from −infinity, the sublevel set on each line has one unbounded branch. Every local minimum births another branch. When two merge at a local maximum, keep the branch with the lower minimum (the unbounded one is oldest) and record its counterpart's dying minimum m against that maximum M. There are as many pairs as real local minima, at most d. The **same pairs** arise if the landscape is flooded from above by retaining the older maximum.

Here is a direct proof of that reversal. Let a minimum at p of height m die at a maximum at q of height M, with p<q. The old bounded branch just below M has p as its unique lowest minimum. On (p,q) the values are strictly between m and M; continuing to the left of p inside the branch and through its other boundary reaches height above M before any height below m. To the right of q, the surviving branch reaches below m before any height above M. Thus at superlevel just above m, the right branch next to p has highest maximum M, and the left branch has a higher maximum. When they merge through p, M dies there. Reflect if p>q. This accounts for all pairs.

## The exact box formula

Choose one pair (m_i,M_i) on each coordinate. Define
```
     m = sum_i m_i,      M = sum_i M_i,
     w = min_i(M_i−m_i).
```
This tuple contributes one bounded sublevel chamber exactly for t in (m,m+w), and one bounded superlevel chamber exactly for t in (M−w,M).

For necessity, take the minimum of F on the closure of a bounded sublevel chamber. It lies in the interior and is a tuple of univariate minima. If the level is above m+w, a coordinate with the smallest width can leave the dying branch at M_i, then reach a strictly lower minimum (or escape to −infinity) while never crossing the chosen level. This contradicts the minimum or boundedness of the chamber. Equality at the threshold was excluded by genericity. For sufficiency take the product of the old bounded sublevel branch intervals immediately before the marked merges at heights M_i. Each endpoint has height M_i and each interval's unique minimum is m_i. The product box has F≥m+w on its boundary; therefore the chamber of that tuple is trapped and its minimum is unique. This also prevents different qualifying tuples from being counted as the same chamber. Apply the same reasoning from above, using reversal of the pairs.

The two intervals for any tuple cannot overlap since M−m=sum_i(M_i−m_i)≥2w. There are at most d^n tuples, so at most d^n bounded sign chambers.

## Affine boundaries and the one component at infinity

Let K be the union of all compact affine level components. The complement of K in R^n has exactly as many bounded chambers as K has components, by Alexander duality in S^n (or Jordan separation and nesting). Adding a disjoint noncompact level component cannot enter a bounded chamber of this complement: it would then lie entirely in that bounded chamber, contradicting noncompactness as a closed component. Conversely each bounded sign chamber is bounded by whole level components, by the regular local level chart, so every level component on its boundary is compact. Thus compact level components and bounded sign chambers have equal counts.

At infinity the equation is a positive diagonal odd-power equation. Projection away from one coordinate identifies its real point set with RP^(n−2): solve the omitted real odd power uniquely, compatibly with homogeneous real scaling. In particular exactly one projective component meets infinity. Therefore in this generic setting the exact projective b0 is one plus the sum of the two interval indicators over all tuples. The bound also holds without generic extrema: small separable coefficient perturbations preserving projective nonsingularity leave the compact real projective topology unchanged (smooth isotopy of regular hypersurfaces), and can be taken generic.

## Sharp examples

Use f_i=T_(2d+1), the Chebyshev polynomial, and t=1/2−n. Each coordinate has d negative internal intervals between consecutive real roots in [−1,1], each containing one minimum at −1. In every one of their d^n product boxes, the center has F=−n and every boundary face has F≥1−n. Thus all boxes contain distinct trapped chambers. In the affine complex chart, all derivative roots have values ±1, so all critical values of F are integers, none equal to t. At complex infinity the diagonal leading equation is also smooth by its partial derivatives. This gives 1+d^n components exactly, including **nine** at d=2, n=3.

The sharp count means simply summing independent one-variable quintics cannot reach the interesting 23–25 range. Retaining the two escape thresholds rather than just the number of extrema turns that failure into an exact test. A higher-component construction must introduce genuine cross-coordinate coupling. This is a marked-gluing model, not a general classification or an absolute shtuka.

## Exact finite replay

The script uses integer extrema for piecewise-linear line landscapes, compares both elder pairings, and independently counts bounded product-grid low and high components. The grid check is valid because the sum is affine on each rectangular cell, and its low corners connect to a minimum corner by coordinate decreases. The replay gives 223 profiles and 15,229 tested levels. The topological proof, not this finite check, applies to smooth polynomials of all degrees.

```js
function elder(h,sgn){
 const x=h.map(v=>v*sgn), order=x.map((v,i)=>i).sort((a,b)=>x[a]-x[b]);
 const p=Array(x.length).fill(-1), ans=[],find=i=>p[i]===i?i:(p[i]=find(p[i]));
 for(const i of order){
  const l=i>0&&p[i-1]>=0?find(i-1):-1,r=i+1<x.length&&p[i+1]>=0?find(i+1):-1;
  if(l<0&&r<0)p[i]=i;else if(l<0||r<0)p[i]=Math.max(l,r);
  else {const lo=x[l]<x[r]?l:r,hi=lo===l?r:l;p[i]=lo;p[hi]=lo;ans.push(sgn===1?[hi,i]:[i,hi]);}
 }
 return ans.sort((a,b)=>a[0]-b[0]);
}
function literal(H,t,sgn){
 const edges=H.map(a=>a.length), S=edges.reduce((a,b)=>a*b,1), step=[1];
 for(let j=1;j<H.length;j++)step.push(step.at(-1)*edges[j-1]);
 const good=new Uint8Array(S), rim=new Uint8Array(S);
 for(let u=0;u<S;u++){
  let x=0;
  for(let j=0;j<H.length;j++){const b=Math.floor(u/step[j])%edges[j];x+=H[j][b];if(b===0||b===edges[j]-1)rim[u]=1;}
  good[u]=+(sgn*(x-t)<0);
 }
 let i0=0;
 for(let u=0;u<S;u++)if(good[u]){
  const Q=[u];good[u]=0;let at=0,z=false;
  while(at<Q.length){
   const a=Q[at++];if(rim[a])z=true;
   for(let j=0;j<H.length;j++){
    const f=Math.floor(a/step[j])%edges[j];
    for(const b of [f? a-step[j]:-1,f+1<edges[j]?a+step[j]:-1])if(b>=0&&good[b]){good[b]=0;Q.push(b);}
   }
  }
  if(!z)i0++;
 }
 return i0;
}
let seed=0x39591c33,tests=0,profiles=0;
const rng=()=>{seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;return seed>>>0;};
for(let q=0;q<225;q++){
 const H=Array.from({length:2+rng()%3},()=>{
  const m=1+rng()%3,b=[];
  for(let j=0;j<m;j++)b.push(4*j-(rng()%100)*8);
  const x=[-10000];for(let j=0;j<m;j++)x.push(Math.max(b[j],b[j-1]??-1000)+1+8*(1+rng()%220),b[j]);
  if(new Set(x).size!==x.length)return null;
  return x.concat(10000);
 });
 if(H.some(a=>!a))continue;
 const P=H.map(x=>{const a=elder(x,1),b=elder(x,-1);if(String(a)!==String(b))throw Error("elder");return a.map(([l,h])=>[x[l],x[h]]);});
 const ranges=[];
 function cart(j,lo,hi,w){
  if(j===P.length){ranges.push([lo,lo+w,hi-w,hi]);return;}
  for(const [a,b] of P[j])cart(j+1,lo+a,hi+b,Math.min(w,b-a));
 }
 cart(0,0,0,Infinity);
 const targets=[...new Set(ranges.flatMap(r=>r.flatMap(x=>[x-.5,x+.5])))];
 for(const t of targets){
  const a=ranges.filter(([l,h])=>l<t&&t<h).length;
  const b=ranges.filter(([,,l,h])=>l<t&&t<h).length;
  if(a!==literal(H,t,1)||b!==literal(H,t,-1))throw Error([H,t,a,b]);
  if(a+b>ranges.length)throw Error("overlap");
  tests++;
 }
 profiles++;
}
console.log({profiles,tests});

```
