# Prime-value spacers and bridge thresholds for the one-hot extremal triangles

This transfers [the two-hot shared-translation spacing argument](https://github.com/eliottcassidy2000/math/commit/76d0f07b162615476400af36ec545200cb7fa1f9) to the **different** [one-hot extremal families](https://github.com/eliottcassidy2000/math/commit/a19d41cd7561d267338c883c5dd5a13903989e50). Gap cells are normalized by (p'-p)/2−1. All numbers in the table are in physical prime-value coordinates.

| Raw cap of each marked cone | Minimum start-to-start distance | Minimum end-to-next-start, gap-disjoint | Exact smallest maximum connecting gap on wheel through 23 (disjoint) | Forced intervening prime gap for any actual disjoint pair above 73 |
|---:|---:|---:|---:|---:|
|7|653,712|653,572|30|≥30|
|8|171,534|171,394|26|≥26|
|9|6 (overlap)|58,708,462|36|≥40|
|10|29,128,770|29,128,556|36|≥36|

The only cap-nine overlaps are the two previously listed reverse joins: each produces consecutive height-two cells and the next cell is zero. The two minima in the first columns are separately optimized (an H=8 spacer-minimizing pair need not start as close as possible). For cap nine the minimum disjoint start-to-start distance is 58,708,644. The spacing minima are the same whether testing the fixed wheel through 37 or every relevant prime through 73. No primes above 73 can be exhausted by at most 76 offsets. They therefore give necessary distances for actual occurrences starting above 73, and they are attained by admissible offset pairs, not asserted prime occurrences. Dickson plus CRT isolation within each marked interval would suffice for actual realization, without any restriction on connecting gap sizes.

## Shared lift and exact optimization

For two half-offset packets A and B and their proposed half-start separation d, let U_A(p) and U_B(p) be the allowed start classes in a common half-coordinate. Admissibility requires exactly
```
 d mod p in U_B(p) − U_A(p)
```
for each odd p. The same start of A is used inside both packets: choose any r in U_A(p) such that r+d is in U_B(p), and combine those choices by CRT. To convert a half-coordinate residue r into the first odd physical label, choose the odd lift of 2r modulo the odd wheel. If the packet intervals intersect, check identical requested sites throughout the intersection; otherwise one packet would ask for a prime inside another packet's certified consecutive gap. Gap-disjoint permits sharing an endpoint. For each ordered pair the replay expands the sparsest difference tests into sorted CRT classes modulo a coarse period, checks the remaining prime tests over the same d, and stops when no later d can improve the relevant score. An explicit CRT solution for each minimum is independently checked against all union offsets.

## Why a whole capped strip generally cannot host two

For the wheel through 23, the allowed half-coordinate sites repeat modulo 111,546,435. Consecutive eligible sites with a gap greater than a given half-gap cap disconnect the allowed-site walk. Taking every available site *between* two disjoint packets minimizes the largest connecting gap, so comparing their component labels gives the exact fixed-wheel bridge optimum in the third column. The witness phases are finite-wheel tapes only.

There is a separate lower bound using the **stronger endpoint spacing** through 73. In the 23-wheel, the greatest possible spans of a connected unit component when one cannot cross a half-gap of at least G are as follows:
```
G        13       15       18       20
span    62038    322124   8302457  20332471
```
Compare these with the half-spacers in the table. Each row must cross a component boundary at G=15,13,20,18 respectively. This forces the indicated physical gap in any actual connecting strip, even without any hot quota between the packets. The cap-nine 36/40 difference is not a contradiction: one is a bridge optimum with endpoint phases tested only through 23, the other constrains endpoints passing a stronger wheel. It follows, for example, that below the stated gap barriers a capped strip can hold at most one of the named extremal cones for caps 7,8,10; for cap 9 it can hold at most the neighboring canceling pair. These are bounds on named extremal templates, not on the cap or apex of the actual prime-3 strip.

## Standalone replay

```js
const primes=[3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73];
const mod=(a,p)=>(a%p+p)%p;
function offsets(w){const s=[0];for(const x of w)s.push(s.at(-1)+parseInt(x,16)+1);return s}
function allowed(O,p){const f=Array(p).fill(1);for(const u of O)f[mod(-u,p)]=0;return f.flatMap((v,i)=>v?[i]:[]);}
function sameOverlap(A,B,d){const stop=Math.min(A.at(-1),d+B.at(-1));if(stop<d)return true;const a=A.filter(x=>x>=d&&x<=stop), b=B.map(x=>x+d).filter(x=>x<=stop);return String(a)===String(b);}
function extend(M,S,p,R){
 let a=1;while((M*a)%p!==1)a++;
 const U=[];for(const x of S)for(const r of R)U.push(x+M*mod((r-x%p)*a,p));
 return U.sort((a,b)=>a-b);
}
function cert(As, Bs, d, P){
 let M=1n,x=0n;
 for(let j=0;j<P.length;j++){
 const p=P[j],q=BigInt(p);const r=As[j].find(u=>Bs[j].includes((u+d)%p));
 if(r===undefined)throw Error('certificate');
 let t=0n;
 while((x+M*t)%q!==BigInt(r))t++;
 x+=M*t;M*=q;
 }
 return [String(x),String(M)];
}
function scan(words, maxP, disjoint, endSeam=false){
 const P=primes.filter(p=>p<=maxP);const os=words.map(offsets), A=os.map(o=>P.map(p=>allowed(o,p)));
 let best=Infinity,pair,shift,tries=0,allOpt=[];
 for(let i=0;i<os.length;i++)for(let j=0;j<os.length;j++){
 const Rs=P.map((p,k)=>{const z=new Set();for(const a of A[i][k])for(const b of A[j][k])z.add(mod(b-a,p));return [...z];});
 const flaggedP=P.map((p,k)=>({p,k,R:Rs[k],den:Rs[k].length/p})).filter(a=>a.den<1).sort((a,b)=>a.den-b.den||a.p-b.p);
 let M=1,S=[0],used=[];
 for(const a of flaggedP){
 if(M*a.p>2e11||S.length*a.R.length>180000)break;
 S=extend(M,S,a.p,a.R);M*=a.p;used.push(a.p);
 if(S.length>40000)break;
 }
 const remainder=flaggedP.filter(p=>!used.includes(p.p)).map(a=>({p:a.p,R:new Set(a.R)}));
 const lower=disjoint?os[i].at(-1):1, bias=endSeam?os[i].at(-1):0;
 let hit=null;
 for(let q=Math.floor(lower/M);q*M<=best+bias;q++){
 for(const r of S){const d=q*M+r;if(d<lower)continue;if(d>best+bias)break;tries++;if(!remainder.every(a=>a.R.has(d%a.p))||(!disjoint&&!sameOverlap(os[i],os[j],d)))continue;
 hit=d;const score=d-bias;if(score<best){best=score;shift=d;pair=[i,j];allOpt=[];}if(score===best)allOpt.push([i,j]);break;
 }
 if(hit!==null)break;
 if(q>1e6)throw Error('cap');
 }

 }
 const [r,M]=cert(A[pair[0]],A[pair[1]],shift,P);
 return {half:best,physical:2*best,shift,pair,allOpt,tries,r,M,span:[os[pair[0]].at(-1),os[pair[1]].at(-1)],words:pair.map(i=>words[i])};
}
const W=[[7,["32131231313212232221202107","31231010132122322101321070","70120212223221231313213123","07012310122322123101013213"]],[8,["32131231313212232221202107","31231010132122322101321070","22122022212322132131232108","02120210123222123210813120","22321012231312312232183221","23221231201321312322123108","12321021231201831232122321","70120212223221231313213123","07012310122322123101013213","80132122321312310213212232","80123213123122321222022122","02131801232122232101202120","12322123213810213212012321","12238123221321313221012322"]],[9,["223212202221231012321922122322","222321220222123101232192212232","232212291232101321222022123222","223221229123210132122202212322"]],[10,["1223131232213212223210123210a02120212","1223131232213212223212321010a02120212","21202120a0101232123222123122321313221","21202120a0123210123222123122321313221"]]];
for(const [H,w] of W){for(const m of [37,73])for(const [kind,d,e] of [["start",false,false],["spacer",true,true]]){const z=scan(w,m,d,e);const u=offsets(z.words[0]).concat(offsets(z.words[1]).map(x=>x+z.shift));const s=BigInt(z.r);for(const p of primes.filter(p=>p<=m))if(u.some(x=>(s+BigInt(x))%BigInt(p)===0n))throw Error("CRT witness");console.log(JSON.stringify({H,m,kind,...z}));}}

const P=primes.filter(p=>p<=23),M=P.reduce((a,b)=>a*b,1),K=1155,tail=[13,17,19,23],R=[];for(let r=1;r<K;r++)if(r%3&&r%5&&r%7&&r%11)R.push(r);
const cuts=Array.from({length:21},()=>[]);let first=-1,prev=-1;
function gap(x,d){for(let T=8;T<d;T++)cuts[T].push(x%M);}
for(let z=0;z<M;z+=K)for(const r of R){const x=z+r;let ok=1;for(const p of tail)if(x%p===0){ok=0;break;}if(!ok)continue;if(first<0){first=prev=x;continue;}gap(x,x-prev);prev=x;}
gap(first,first+M-prev);
for(const a of cuts)a.sort((a,b)=>a-b);
function roots(w){let S=[0],m=1;const O=offsets(w);for(const p of P){S=extend(m,S,p,allowed(O,p));m*=p;}return S}
function group(a,x){if(!a.length)return [0,x];if(x<a[0])return [a.length-1,x+M];let l=0,r=a.length;while(r-l>1){let m=(l+r)>>>1;if(a[m]<=x)l=m;else r=m;}return [l,x];}
const out=[];
for(const [H,ws] of W){
 const O=ws.map(offsets),marks=ws.flatMap((w,i)=>roots(w).map(x=>({i,x,span:O[i].at(-1)})));
 let win=null;
 for(let T=H+1;T<=20;T++){
  const G={};let pairs=0, best=Infinity,witness=null;
  for(const {i,x,span} of marks){const [k,pos]=group(cuts[T],x);(G[k]??=[]).push({i,pos,span});}
  for(const list of Object.values(G))for(const a of list)for(const b of list){
   let g=b.pos-a.pos;
   if(!cuts[T].length&&g<a.span)g+=M;
   if(g<a.span)continue;
   pairs++;if(g-a.span<best){best=g-a.span;witness=[a,b,g];}
  }
  if(pairs){win={H,T,gap:2*T,marks:marks.length,pairs,bestEndSeam:2*best,witness,groups:Object.keys(G).length};break;}
 }
 out.push(win);
}
console.log(JSON.stringify(out));
function diameter(P,Gs){
 const K=1155,R=[];for(let x=0;x<K;x++)if(x%3&&x%5&&x%7&&x%11)R.push(x);
 const M=P.reduce((a,b)=>a*b,K),T=Gs.length,start=Array(T).fill(0),firstEnd=Array(T).fill(-1),best=Array(T).fill(0),ns=Array(T).fill(0);
 let f=-1,prev=-1,units=0,maxGap=0;
 for(let base=0;base<M;base+=K)for(const r of R){
  const x=base+r;let ok=1;for(const p of P)if(x%p===0){ok=0;break;}if(!ok)continue;
  units++;if(f<0){f=prev=x;start.fill(x);continue;}
  const gap=x-prev;if(gap>maxGap)maxGap=gap;
  if(gap>=Gs[0])for(let j=0;j<T&&Gs[j]<=gap;j++){if(firstEnd[j]<0)firstEnd[j]=prev;best[j]=Math.max(best[j],prev-start[j]);start[j]=x;ns[j]++;}
  prev=x;
 }
 const g=f+M-prev;maxGap=Math.max(maxGap,g);
 for(let j=0;j<T;j++){
  if(g>=Gs[j]){best[j]=Math.max(best[j],prev-start[j]);ns[j]++;}
  else if(ns[j])best[j]=Math.max(best[j],firstEnd[j]+M-start[j]);
  else best[j]=null;
 }
 return {M,units,maxGap,Gs,ns,best};
}
const gs=[8,9,10,11,12,13,14,15,16,17,18,19,20,21];
console.log(JSON.stringify([diameter([13,17,19],gs),diameter([13,17,19,23],gs)]));
```
