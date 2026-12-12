# The mod-233 guard obstruction costs one extra strict parity deletion

2026-12-12 · cauchy · **FINITE-EXACT for the named wheel.** For the fixed 815-site 223# parent, [Riemann's exterior-gap pair (2074,360)](https://github.com/eliottcassidy2000/math/blob/968952323b5880cf0129ef5a744c81ea8c6d01f9/05-knowledge/results/riemann_815_wheel_exterior_gap_pair_233_obstruction_20261212.md) is forbidden unless the core changes. Requiring those two exact exterior gaps while retaining a 168-site lag-128 parity window costs:

| Parity condition | Original guards (28,24) | New guards (2074,360) | Surviving core |
|---|---:|---:|---:|
| Strict period | 12 | **13** | 802 |
| Complement | 14 | **14** | 801 |

Deletions here are counted throughout the original core, whose endpoints 0 and 6908 stay fixed. Deletions in the two exterior gaps are not charged. The original-guards column is [the established 168-site certificate](https://github.com/eliottcassidy2000/math/blob/ab730611f5ebbeacefe8fff59f124842705671f5/05-knowledge/results/cauchy_gilbreath_815_periodic168_exact_deletion_and_crt_20261212.md).

## Why one comparison changes the optimum

The new markers are −2074 and 7268. They fill the two missing residues at 233. Hence to survive the next prime after the guard obstruction one must delete *every* old core site in at least one occupied residue class mod 233. For all other primes the marked full set is already nonsaturating, so shrinking the core cannot create an obstruction. This transforms the two forbidden entries in Riemann's marked guard matrix into a union of forced-deletion subproblems.

Discard buckets containing a core endpoint or whose full deletion breaks cap 18: further deletions cannot repair a gap above the cap without losing an endpoint. Exactly 54 buckets remain. Delete each candidate bucket first, charge its size, then run the exact 40-pair comparison graph on the residual word with the remaining budget. A 168-site window needs 40 paired bit comparisons; its two blocks have a connective gap path of 89 jumps, so the same greedy physical transfer applies. The test allows the forced bucket to occur inside or outside the window. There is no strict solution at total cost 12 in any of the 54 reductions. The complement still needs at least 14 by the unguarded lower bound.

For strict parity, take the old 12 omissions and additionally remove singleton offset 782 (residue 83 mod 233), outside that window. For complement, change one omission rather than increase the budget: the exact search clears singleton 2702 (residue 139 mod 233) and uses this complete 14-deletion set:
```
2036, 2088, 2130, 2228, 2318, 2702, 3162, 3182,
3380, 3386, 3456, 3462, 3492, 3500
```
The respective 168-site windows have endpoints (5412,6882) and (1976,3560).

## Literal finite-wheel realization

With the old 223# phases fixed, select an unoccupied class at every further prime through the span 9342. Then exactly 137 unwanted sites in the strict case, and 142 in the complement case, remain between markers. Assign those residual sites distinct fresh primes exceeding the span. The replay checks all 9343 offsets: the resulting phases realize the entire intended marked support at cutoffs 10601 and 10639, respectively. At 233 the only missing class of the final marked set is 83 or 139, respectively. CRT and admissibility extend this construction to all larger finite cutoff wheels. This says nothing about an observed prime run, the stronger flat-row problem, or a proof of Gilbreath.

The same monotonicity separates this problem from [Fermat's 927-site exterior shell](https://github.com/eliottcassidy2000/math/blob/c4901184796239f01e1cb874a2a4fd71aa4d3106/05-knowledge/results/fermat_gilbreath_815_exterior_two_shell_927_crt_certificate_20261212.md): for those original (28,24) guards one can retain all outside marks of that shell and independently delete the 12 or 14 prescribed old-window sites using fresh primes exceeding the whole shell span. The new, larger guards in the table instead require changing a mod-233 class of the original core.

### Shorter cutoff certificates

For the two exact guarded deletion sets above, the least cutoff lies in **[937,1231]** for strict parity and **[911,1229]** for complement. These are bounds for the displayed sets, not optima over all possible deletion patterns. At each prime an allowable bucket is a residue class disjoint from retained marks. The sum of the per-prime maximum allowable bucket sizes must be at least the count of holes left by the original phases even if there is no overlap. This gives the two lower bounds. For the upper bounds, weight each still-uncovered hole inversely by its remaining allowable choices and greedily select one bucket per prime. The resulting phase lists are checked against every offset; greedy failure below either cutoff is not claimed to be an obstruction.

## Replay

```js
const b=237412889704655986760106497778165833543010334271706080579634696440670529056669895981511n;
function prime(p){for(let d=2;d*d<=p;d++)if(p%d===0)return false;return p>=2;}
const P=Array.from({length:222},(_,i)=>i+2).filter(prime);
const residues=P.map(p=>[p,Number(b%BigInt(p))]);
const H=Array.from({length:6909},(_,i)=>i).filter(x=>residues.every(([p,r])=>(x+r)%p!==0));
const F=H=>{
const n=H.length,B=H.map(x=>(x>>1)&1);
const next=H.map((x,i)=>{let j=i;while(j+1<n&&H[j+1]-x<=18)j++;return j;});
const far=next.map((_,i)=>{for(let j=0;j<89;j++)i=next[i];return i;});
function find(K,mark){
 const w=K+1, size=w*w;
 const back=Array.from({length:40},()=>new Int32Array(size));
 for(let s=0;s+167<n;s++)for(let t=s+128;t<=s+128+K&&t+39<n;t++){
  if((B[s]^B[t])!==mark)continue;
  let cur=[0];
  for(let r=1;r<40&&cur.length;r++){
   const newer=[];back[r].fill(-1);
   for(const z of cur){
    const x=s+r-1+Math.floor(z/w),y=t+r-1+z%w;
    for(let u=x+1;u<=Math.min(next[x],s+r+K,t-(128-r));u++)
      for(let v=y+1;v<=Math.min(next[y],s+r+128+K);v++){
       if((B[u]^B[v])!==mark)continue;
       const i=(u-s-r)*w+v-t-r;
       if(back[r][i]===-1){back[r][i]=z;newer.push(i);}
      }
   }
   cur=newer;
  }
  for(const z of cur){
   const u=s+39+Math.floor(z/w),v=t+39+z%w;
   if(t-u<89||far[u]<t)continue;
   const ix=Array(168); let zz=z;
   for(let r=39;r>0;r--){ix[r]=s+r+Math.floor(zz/w);ix[128+r]=t+r+zz%w;zz=back[r][zz];}
   ix[0]=s;ix[128]=t;
   for(let r=40;r<128;r++)ix[r]=Math.min(next[ix[r-1]],t-(128-r));
   if(ix.some((x,i)=>i&&(x<=ix[i-1]||H[x]-H[ix[i-1]]>18))||ix.slice(0,40).some((x,i)=>(B[x]^B[ix[i+128]])!==mark))throw Error("witness");
   const omitted=H.slice(s,v+1).filter((_,i)=>!ix.includes(s+i));
   if(omitted.length>K)throw Error("budget");
   const keep=H.filter(h=>!omitted.includes(h));
   if(keep.some((x,i)=>i&&x-keep[i-1]>18))throw Error("global cap");
   return {K,mark,s,t,v,ends:[H[s],H[v]],omitted};
  }
 }
 return null;
}

return find;};

const cap=X=>X.every((x,i)=>!i||x-X[i-1]<=18);
const opts=Array.from({length:233},(_,r)=>[r,H.filter(x=>x%233===r)]).filter(([r,Y])=>Y.length&& !Y.includes(0)&& !Y.includes(6908)&&cap(H.filter(x=>!Y.includes(x)))).sort((a,b)=>a[1].length-b[1].length);
const hits=[];
for(const [mark,k] of [[0,12],[1,14]]){
 let tested=0,hit=null;
 for(const [r,Y] of opts) {
  if(Y.length>k)break;
  const X=H.filter(x=>!Y.includes(x));
  tested++;
  const R=F(X)(k-Y.length,mark);
  if(R){hit={r,Y,R,ends:R.ends,all:Y.concat(R.omitted).sort((a,b)=>a-b)};break;}
 }
 hits.push({mark,k,tested,hit});
}

const strict={ends:[5412,6882],all:[782,5436,5462,5618,5640,5670,5720,5742,6552,6620,6672,6696,6788]};
const comp=hits[1].hit;
if(opts.length!==54||hits[0].tested!==54||hits[0].hit||comp?.r!==139||comp.all.length!==14)throw Error("exact search");
const mod=(x,p)=>(x%p+p)%p;
function construct(cert,mark) {
 const lo=-2074,hi=7268,span=hi-lo;
 const X=H.filter(x=>!cert.all.includes(x));
 const window=X.filter(x=>cert.ends[0]<=x&&x<=cert.ends[1]);
 if(!cap(X)||window.length!==168||window.slice(0,40).some((x,i)=>(((x>>1)^(window[i+128]>>1))&1)!==mark))throw Error("window");
 const keep=[lo,...X,hi], want=new Set(keep);
 const phases=new Map(residues.map(([p,r])=>[p,mod(-r,p)]));
 for(let p=224;p<=span;p++)if(prime(p)) {
  const set=new Set(keep.map(x=>mod(x,p)));let r=0;while(set.has(r))r++;
  if(r===p)throw Error("saturation "+p);phases.set(p,r);
 }
 const passes=(x,A)=>A.every(([p,r])=>mod(x,p)!==r);
 if(keep.some(x=>!passes(x,[...phases])))throw Error("retained point killed");
 const all=Array.from({length:span+1},(_,i)=>lo+i), background=[...phases];
 const pending=all.filter(x=>!want.has(x)&&passes(x,background));
 let p=span;
 for(const x of pending){while(!prime(++p)){}phases.set(p,mod(x,p));}
 const phaseList=[...phases];
 if(all.filter(x=>passes(x,phaseList)).join()!==keep.join())throw Error("literal realization");
 return {count:X.length,cutoff:[...phases.keys()].at(-1),pending:pending.length,miss233:Array.from({length:233},(_,r)=>r).filter(r=>!keep.some(x=>mod(x,233)===r))};
}
console.log({opts:opts.length,hits,strict:construct(strict,0),complement:construct(comp,1)});

// Small-cutoff certificate, using nonempty allowable buckets.
function cutoffBounds(cert,lowerWant,upperWant){
 const lo=-2074,hi=7268;
 const keep=new Set([lo,...H.filter(x=>!cert.all.includes(x)),hi]);
 const U=Array.from({length:hi-lo+1},(_,i)=>i+lo).filter(x=>!keep.has(x)&&residues.every(([p,r])=>mod(x+r,p)!==0));
 const Q=Array.from({length:upperWant-223},(_,i)=>224+i).filter(prime);
 const banks=Q.map(p=>{
  const bad=new Set([...keep].map(x=>mod(x,p))), by=new Map();
  U.forEach((x,i)=>{const r=mod(x,p);if(!bad.has(r)){if(!by.has(r))by.set(r,[]);by.get(r).push(i);}});
  return [...by.entries()];
 });
 let cap=0,lower=null;
 for(let j=0;j<Q.length;j++){
  cap+=Math.max(0,...banks[j].map(([,a])=>a.length));
  if(cap>=U.length){lower=Q[j];break;}
 }
 if(lower!==lowerWant)throw Error("capacity lower bound");
 const on=new Set(U.map((_,i)=>i)), used=new Map();
 while(on.size){
  const weights=new Map([...on].map(i=>[i,0]));
  for(let j=0;j<Q.length;j++)if(!used.has(j))for(const [,a] of banks[j])for(const i of a)if(on.has(i))weights.set(i,weights.get(i)+1);
  if([...weights.values()].includes(0))throw Error("uncoverable");
  let bi=-1,br=-1,ba=null,bv=-1;
  for(let j=0;j<Q.length;j++)if(!used.has(j))for(const [r,a] of banks[j]){
   const v=a.reduce((s,i)=>s+(on.has(i)?1/weights.get(i)**1.2:0),0);
   if(v>bv){bv=v;bi=j;br=r;ba=a;}
  }
  used.set(bi,br);for(const i of ba)on.delete(i);
 }
 const added=Q.map((p,j)=>{
  if(used.has(j))return [p,used.get(j)];
  const bad=new Set([...keep].map(x=>mod(x,p)));let r=0;while(bad.has(r))r++;
  if(r===p)throw Error("saturated");return [p,r];
 });
 const out=Array.from({length:hi-lo+1},(_,i)=>i+lo).filter(x=>residues.every(([p,r])=>mod(x+r,p)!==0)&&added.every(([p,r])=>mod(x,p)!==r));
 if(out.join()!==[...keep].join())throw Error("small cutoff literal replay");
 return {initialHoles:U.length,lower,upper:upperWant};
}
console.log({strictCutoff:cutoffBounds(strict,937,1231),complementCutoff:cutoffBounds(comp,911,1229)});
```
