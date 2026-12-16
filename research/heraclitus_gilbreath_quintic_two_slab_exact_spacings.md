# Exact two-slab quintic spacing spectra for short frozen windows

The [quintic resonance construction](https://github.com/eliottcassidy2000/math/blob/fbb6ec27b114f91383bf25e60613344d0dcdcae1/research/gilbreath-two-slab-quintic-resonance-quartic-cutoff.md) exhibits a 420 payment at separation 17. The [quartic aperture](https://github.com/eliottcassidy2000/math/blob/e5c4362fc8b5957c560f25422ef846609a9f0c25/research/gilbreath-two-slab-exact-newton-repair-aperture.md) suggests checking every spacing, not assuming the gain is monotone. Two exact results follow.

Take two length-L intervals starting at 0 and D≥L. Each of two competing selections uses L/2 sites in each interval and they agree in total binomial moments through grade four. Their grade-five difference is the payment. This is a shared lower-moment fiber, not necessarily the uniform half-density center.

* For L=8, the only nonzero payments at **any disjoint spacing** are ±420 at D=17. They require exactly 12 distinct changes. All other spacings give zero quintic aperture.
* For L=12, the maximum is 30D except at exactly 33 spacings. The last exception is D=73, where it jumps to **32,550**; that is the largest exceptional payment. From D=74 onward the maximum is 30D. This classifies maxima, not all payments in the length-12 case.

## Exchange signatures and the finite cutoff

A signed occupancy vector in {−1,0,1}^L with total zero is exactly a difference of half-full subsets: its equal positive and negative supports can be padded with a common subset of the zero sites. Thus the sign enumeration does not relax distinctness. If local Newton jets are a and b, the combined jet is a_j+Σ_{i≤j}binom(D,j−i)b_i. At each lower key retain its possible fifth moments and least support sizes. The key to pair with a given right jet is forced by the four lower equations.

For j=2,3,4, after earlier steps have forced a_i=b_i=0 for i<j−1, the jth equation is a_j+b_j+Db_(j−1)=0. The sharp local absolute bounds on |a_j| under just those earlier vanishings are (48,40,16) for L=8 and (180,243,160) for L=12, by the local table. Hence all local grades 1–3 vanish once D>96 or D>486 respectively. On this locked tail the length-8 local table has only (grade 4, grade 5)=(0,0); for length 12 it has {(−30,−105),(0,0),(30,105)}. Opposite grade-four arms then give maximal 30D exactly. This cuts the infinite problem to finite integer checks.

For L=12,D=73, take the left positive sites {2,3,7,11}, negative sites {0,6,8,9}; on the right in local coordinates take +{2,3,5,11}, −{0,4,8,9}. Each can be padded to six sites per selection. The two local jets are (0,0,1,41,154,295) and (0,0,−1,32,138,281). Translation by 73 gives combined (0,0,0,0,0,32550). For L=8, the already published 420 witness has three positive and three negative sites per window. An independent enumeration of all 632,100 half-full board selections across D=8,…,136 confirmed that no other spacing gives any nonzero aperture there.

## Exact replay

Numbers in this replay are exact JavaScript integers throughout: L≤12, D≤486, and the largest products in the binomial translations lie far below 2^53.

~~~js
const C=(x,k)=>{let z=1;for(let i=1;i<=k;i++)z=z*(x-i+1)/i;return z};
function local(L){
 const r=5,W=Array.from({length:L},(_,x)=>Array.from({length:6},(_,j)=>C(x,j)));
 const V=Array(6).fill(0),T=new Map(),B=[0,0,0];
 function f(x,w){
  if(x===L){
   if(V[0])return;
   for(let j=2;j<=4;j++)if(V.slice(1,j-1).every(v=>!v))
    B[j-2]=Math.max(B[j-2],Math.abs(V[j]));
   const k=V.slice(1,5).join(",");
   if(!T.has(k))T.set(k,{v:V.slice(),m:new Map(),hi:-Infinity});
   const z=T.get(k);
   z.hi=Math.max(z.hi,V[5]);
   if(w<(z.m.get(V[5])??Infinity))z.m.set(V[5],w);
   return;
  }
  for(let s=-1;s<=1;s++){
   for(let j=0;j<=r;j++)V[j]+=s*W[x][j];
   f(x+1,w+Math.abs(s));
   for(let j=0;j<=r;j++)V[j]-=s*W[x][j];
  }
 }
 f(0,0);return {T,B};
}
for(const L of [8,12]){
 const {T,B}=local(L),cut=2*Math.max(...B);
 if(String(B)!==(L===8?"48,40,16":"180,243,160"))throw B;
 const tail=[...T.values()].filter(z=>z.v.slice(1,4).every(v=>!v))
   .flatMap(z=>[...z.m.keys()].map(j=>[z.v[4],j])).sort((a,b)=>a[0]-b[0]);
 if(JSON.stringify(tail)!==(L===8?"[[0,0]]":"[[-30,-105],[0,0],[30,105]]"))throw tail;
 const exceptions=[];
 for(let D=L;D<=cut;D++){
  let best=0;const pos=new Map(),Q=Array.from({length:5},(_,j)=>C(D,j));
  for(const b of T.values()){
   const tr=j=>{let s=0;for(let i=1;i<=Math.min(j,4);i++)s+=b.v[i]*Q[j-i];return s;};
   const a=T.get([1,2,3,4].map(j=>-tr(j)).join(","));
   if(!a)continue;
   const cc=tr(5);
   best=Math.max(best,cc+a.hi+b.hi);
   if(L===8)for(const [x,p] of a.m)for(const [y,q] of b.m){
    const s=cc+x+y;if(s>0)pos.set(s,Math.min(pos.get(s)??Infinity,p+q));
   }
  }
  if(L===8 && String([...pos])!==(D===17?"420,12":""))throw [D,[...pos]];
  if(best!==(L===8?0:30*D))exceptions.push([D,best]);
 }
 if(L===8 && String(exceptions)!=="17,420")throw exceptions;
 if(L===12 && (exceptions.length!==33 || String(exceptions.at(-1))!=="73,32550"
    || Math.max(...exceptions.map(x=>x[1]))!==32550))throw exceptions;
 console.log(L,T.size,exceptions);
}
~~~

This supplies an exact spacing screen before looking for favorable orientations on a pre-existing flip board. None of the masks has been located on a prescribed prime tape.
