# The cap-nine 125-cell extremizer has three admissible shapes

[Parmenides found an all-prime-admissible 127-gap word](https://github.com/eliottcassidy2000/abstract-structures/blob/c7ddc0f7318885c39a08446762a66f9b465a068f/abstract-concepts/gilbreath-cap-nine-125-admissible-extremizer.md) attaining the [unconditional 125-cell upper bound](https://github.com/eliottcassidy2000/math/blob/942a62886b8ebf1ea6f7e9a79ab8383c9cc3e2e4/research/hardy-gilbreath-cap-nine-depth-two-wheel-125.md) in the admissible-shape relaxation. A complete path enumeration gives exactly **three** admissible words up to reversal, all of raw span **1080**. Of the six words that survive through prime 41, the three rejected words each fail at **43** and at no other prime. The three admissible words give depth-two histograms (zero, three, six) of **(61,57,7)**, **(59,59,7)** and **(59,59,7)**. In each word the longest contiguous positive run has exactly **six** cells.

In particular, if an actual 125-cell cap-nine extremizer starts above 19, it has at least **59 literal zeros**, and its longest positive part is six. No such actual extremizer is known. To apply the prime-43 admissibility rule, starts 23 through 41 were already checked in the 125 bound. The start 43 has first three half-gaps 2,3,3; the two first differences 1 and 0 fail the common residue test. Therefore an actual 125 extremizer must start above 43 and pass the rule. This does not bound the positive run in a nonextremal zero-inclusive block; for that different question [the positive-only wheel](https://github.com/eliottcassidy2000/abstract-structures/blob/26d5cb9c8d00ae99f14fefa086e079f09f9086c6/abstract-concepts/gilbreath-positive-depth-two-mod-three-wheel.md) gives at most 16 cells under cap nine.

## Lossless trimming and full enumeration

Only the residue-one rail can reach 127 gaps. Before refining a wheel component, trim every site that lies on no qualifying path. Compute the longest forward arrivals with last gap d and backward departures with first gap e. Keep a site if either alone reaches 127 or if their compatible sum does. Since both paths are strictly increasing in the common orientation, a compatible join intersects only at the chosen site. Trimming depends on this exact last-gap state, not just membership in the same component. Adding a new modulus can only delete paths, so an impossible site never needs restoration.

The retained carrier counts through 19,23,29,31,37,41 are 2,7,1,1,2,2. After 41 the two carriers contain 130 and 131 sites, with half-span 540. Enumerate every 127-edge path inside them and identify reversals. For each word test all primes through 128; no larger prime can be covered by 128 sites. The attached replay gives the canonical words, all obstructions and the depth-two counts. This independently reproduces Parmenides's witness (in the opposite orientation) and gives two more, without claiming prime realizations. Parmenides's conditional Dickson construction applies to each word separately.

## Standalone replay

```js
function wheel(T,P){
 const H=9,W=4849845,unit=new Uint8Array(W).fill(1);
 for(const p of [3,5,7,11,13,17,19])for(let i=0;i<W;i+=p)unit[i]=0;
 const ok=x=>unit[x%W];
 let cut=0,prev=-1;for(let x=0;x<W;x++)if(ok(x)){if(prev>=0&&x-prev>9){cut=x;break}prev=x}
 if(!cut)throw Error('missing cut');
 const E=Array.from({length:10},(_,d)=>Array.from({length:9},(_,i)=>i+1).filter(e=>Math.abs(d-e)%3===1));
 function hi(a){
  const M=a[a.length-1],map=new Int32Array(M+1),D=new Uint16Array(10*a.length);map.fill(-1);
  let high=0;
  for(let i=0;i<a.length;i++){
   const x=a[i];map[x]=i;
   for(let d=1;d<=9&&d<=x;d++){
    const u=map[x-d];if(u<0)continue;
    let b=1;
    for(const e of E[d]){const f=D[u*10+e];if(f&&f+1>b)b=f+1;}
    D[i*10+d]=b;if(b>high)high=b;
   }
  }return [high,D];
 }
 function trim(a,T){
  const [h,L]=hi(a);if(h<=T)return null;
  const M=a.at(-1),b=a.map((_,i)=>M-a[a.length-1-i]);
  const [,R]=hi(b);
  return a.filter((_,i)=>{
   const u=10*i,v=10*(a.length-1-i);
   for(let d=1;d<=9;d++){
    if(L[u+d]>T||R[v+d]>T)return true;
    if(L[u+d])for(const e of E[d])if(R[v+e]&&L[u+d]+R[v+e]>T)return true;
   }return false;
  });
 }
 function add(A,S){
  if(A.length<=T)return;
  const raw=A.map(x=>x-A[0]);const t=trim(raw,T);if(!t)return;
  const a=t.map(x=>x-t[0]),M=a.at(-1);
  const f=a.join(),b=a.map((_,i)=>M-a[a.length-1-i]).join(), key=f<b?f:b;
  if(S.has(key))return;
  const [h]=hi(a);if(h>T)S.set(key,[a,h]);
 }
 let S=new Map,A=[],stats=[];
 for(let x=cut;x<cut+W;x++)if(ok(x)){
  if(A.length&&x-A[A.length-1]>H){add(A,S);A=[];}A.push(x);
 }
 add(A,S);
 const report=(p)=>[p,S.size,Array.from(S.values()).reduce((h,z)=>Math.max(h,z[1]),0)];
 stats.push(report(19));
 for(const p of P){
  const F=new Map;
  for(const [key,z] of S){
   const a=z[0]; let seen=new Set(a.map(x=>x%p));
   if(seen.size<p){F.set(key,z);continue;}
   for(let b=0;b<p;b++){
    let B=[];
    for(const v of a)if(v%p!==b){
     if(B.length&&v-B[B.length-1]>H){add(B,F);B=[];}B.push(v);
    }
    add(B,F);
   }
  }
  S=F;stats.push(report(p));if(S.size===0)break;
 }
 return {stats,shape:Array.from(S.values()).map(v=>v[0])};
}
function maximal(S){
 const words=new Map;
 for(const a of S){
  const rows=[];
  function go(i,d,g){
   if(g.length===127){const id=g.join(""),rev=g.slice().reverse().join("");const key=id<rev?id:rev;if(!words.has(key))words.set(key,g.slice());return;}
   if(g.length+a.length-1-i<127)return;
   for(let j=i+1;j<a.length&&a[j]-a[i]<=9;j++){
    const e=a[j]-a[i];if(d&&Math.abs(d-e)%3!==1)continue;
    g.push(e);go(j,e,g);g.pop();
   }
  }
  for(let i=0;i<a.length-127;i++)go(i,0,[]);
 }
 const prime=p=>{for(let i=2;i*i<=p;i++)if(p%i===0)return false;return p>=2};
 return Array.from(words.values(),g=>{
  const D=[0];for(const h of g)D.push(D.at(-1)+2*h);
  const defects=[];for(let p=2;p<=128;p++)if(prime(p)&&new Set(D.map(d=>d%p)).size===p)defects.push(p);
  const a=g.slice(1).map((x,i)=>Math.abs(x-g[i])), b=a.slice(1).map((x,i)=>Math.abs(x-a[i]));
  const hist=[0,0,0];let s=0,long=0;for(const e of b){hist[e/3]++;s=e?s+1:0;long=Math.max(long,s)}
  return {key:g.join(""),span:D.at(-1),defects,hist,long};
 });
}
const r=wheel(126,[23,29,31,37,41]);
if(JSON.stringify(r.stats)!=="[[19,2,154],[23,7,148],[29,1,129],[31,1,129],[37,2,129],[41,2,127]]")throw Error("wheel");
const rows=maximal(r.shape);
const summary=rows.map(({span,defects,hist,long})=>[span,defects,hist,long]).map(JSON.stringify).sort();
const want=["[1080,[43],[61,57,7],6]","[1080,[43],[61,57,7],6]","[1080,[43],[63,55,7],6]","[1080,[],[59,59,7],6]","[1080,[],[59,59,7],6]","[1080,[],[61,57,7],6]"];
if(summary.join()!==want.join())throw Error("words");
console.log(rows);
```
