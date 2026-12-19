# One prime anchor and four exact gap reads certify the colored Gilbreath panel

2026-12-19. With common source cap 36, **all measured mod-8 colors** and starting prime 3 supplied, an exact shared-source forward audit certifies all 8,191 later wall depths from **five additional source reads** (initial nine-read witness below). This is a feasible schedule, not a lower bound for this or other observers. It is a different input model from [the parity-only 2,277-read certificate](https://github.com/eliottcassidy2000/math/blob/9ecc3fe88fbae80e56b84f9c787c94e971acf99a/research/heraclitus-gilbreath-entry-parity-mixed-2277-certificate.md), which does not have the measured mod-8 gate colors. It does not use the withdrawn same-sign shortcut, and it does not claim that any of the supplied colors follow from prime structure.

## Initial nine-read schedule

Read the anchor at cut 3 (prime **11**, counting the initial 3 at cut zero). The first three source colors have least positive representatives (1,1,2). The anchor gives their half-gap sum (11−3)/2=4, so all three are exact without individual reads. Then read these eight source entries, numbered from zero:

| Source index | Half-gap |
|---:|---:|
| 7 | 3 |
| 19 | 3 |
| 38 | 3 |
| 66 | 5 |
| 203 | 9 |
| 204 | 1 |
| 664 | 7 |
| 1942 | 14 |

If exact gaps are the only reads allowed, fix all eleven indices (0,1,2 and the eight listed). Every other source lies between its least positive representative mod 8 and the greatest value in that class at most 36. In particular, source color zero has lower bound 8; **only interior** color zero can start from 0.

## Stronger anchor placement: five total reads

Move the sole anchor from 11 to **347 (cut 67)**. The measured source color representatives through cut 67 sum to 172, exactly (347−3)/2. Since each excess above its positive representative is nonnegative, that one prime anchor fixes **all first 67 half-gaps**, including seven of the eleven required by the fixed certificate: 0,1,2,7,19,38,66. Only four individual gap reads remain: 203,204,664,1942. Thus the same forward proof works with **five total reads** and the same measured colors. Any completion compatible with this enlarged anchor block is still in the already verified eleven-source box, so no heuristic reoptimization is needed. This is also only an upper bound.

A second five-read split is **three anchors and two exact gaps**. Use anchors 347, 1259 and 1279, and read indices 664 and 1942. Between 1259 and 1279 the two relevant half-gaps (203 and 204) have color 1 and positive representative 1 each. Their sum is 10, so both have upper bound 9. The forward check still passes when the former cap 1 at 204 is raised to 9; index 203 already had upper cap 9. Replacing the two remaining exact gaps by their pairs of adjacent endpoint primes gives a **seven-anchor-only** bank: 347, 1259, 1279, 4973, 4987, 16843, 16871 (plus the initially known 3). These are feasible alternatives, not minima.

The eleven-gap-only bank is inclusion-minimal for the exact forward test. Removing its entries in sorted order first causes the verifier to miss wall depths 1,1,2,8,26,61,96,262,262,934,2676 respectively. These are failures of the bound, not necessarily actual counterexamples to the wall condition. Within the gap-only model for this verifier, the first three marked gaps are individually necessary even when *all other 8,191 gaps are read*: at depths 1,1,2 respectively. The eight later gaps need not be individually mandatory with a different bank.

## Soundness and discovery

At each node take the minimum of the directed one-level upper bound and the [exact two-level shared-source maximum](https://github.com/eliottcassidy2000/math/blob/f7c0599eb26088b8693c35cd68afff99ceb502b4/research/heraclitus-gilbreath-exact-two-level-residue-diamond.md) on its three grandparent domains, also checking both directed child colors and the apex color. The maximum over each local box is monotone in the three upper bounds. The true fold belongs to every such box by induction on depth, so meeting every reported wall bound gives a universal certificate for all source tapes consistent with this data. This algorithm uses the shared middle value rather than replacing it by independently chosen siblings or dropping the child constraints.

To discover the schedule, start with [the directed observer's 222 named sources](https://github.com/eliottcassidy2000/math/blob/ca82b5f898593ac488909fac44bfdb803019b091/research/littlewood-gilbreath-oriented-sibling-source-read-minimum.md). Try removing contiguous batches in that ordered list, split any failed batch in half, and retain a removal only after verifying all walls. It drops 211, leaving the eleven displayed. Then the first anchor compresses three remaining reads into one. This is an offline exploration and does not assign costs to choosing the schedule. The comparison with [136 mixed reads](https://github.com/eliottcassidy2000/math/blob/1505ca317aa728d1771a6ea4032114fee99d7006/research/cauchy-gilbreath-mixed-prime-anchor-gap-budget.md) is between different verifiers with the same measured-color inputs, not a contradiction of the exact optimum for the less expressive verifier.

The 11-equivalent source box also gives a full binary reset by **row 3,070** using this particular bound; its maximum at row 64 is still 25. Hence later wall reads need no further measured colors after row 3,070: binary absolute difference is XOR, so the suffix is determined by parity. This is a much later certified reset than strategies with more source/interior data; the five-read result concerns source reads only.

There is also a global lower bound **within the gap-only version of this particular forward verifier**. Withhold each of the five disjoint intervals `[0,1), [1,2), [2,3), [3,14), [135,434)` in turn and supply every gap outside it. The verifier first misses depths 1, 1, 2, 8, 547 respectively. By monotonicity in the upper box, every successful gap-only bank must meet every interval. Thus the verifier's gap-only optimum lies between five and eleven. This says nothing about the mixed-read optimum, since an anchor can constrain gaps in an entire prefix.

## Exact replay

Only the fixed eleven-source check is needed; the code also checks the cap-only and initial directed control. The shared gate is memoized by the three upper endpoints and the three output colors; the input colors are determined by the endpoint residues. The source tier and later tiers have separate caches because only the source is strictly positive.

```js
function diamond(M,r,s,t,c,d,e,Lx,Ux,Ly,Uy,Lz,Uz){
 const mod=x=>((x%M)+M)%M;
 let best=-1;
 // A sign is the direction of outer minus middle for each lower child.
 const xup=mod(r-s), xdn=mod(s-r), zup=mod(t-s), zdn=mod(s-t);
 for(const a of [-1,1]){if(mod(a*(r-s))!==c)continue;
 for(const b of [-1,1]){if(mod(b*(t-s))!==d)continue;
 let lo=Ly,hi=Uy;
 if(a>0)hi=Math.min(hi,Ux);else lo=Math.max(lo,Lx);
 if(b>0)hi=Math.min(hi,Uz);else lo=Math.max(lo,Lz);
 lo+=mod(s-lo);hi-=mod(hi-s);if(lo>hi)continue;
 for(const g of [-1,1]){
  if(mod(g*(c-d))!==e)continue;
  const cx=g*a,cz=-g*b,cy=g*(b-a);
  let tx, tz;
  if(cx>0&&a<0)tx=Ux+xdn;
  if(cx<0&&a>0)tx=Lx-xup;
  if(cz>0&&b<0)tz=Uz+zdn;
  if(cz<0&&b>0)tz=Lz-zup;
  const val=y=>{
   const x=cx>0?(a>0?Ux:Math.min(Ux,y-xdn)):(a<0?Lx:Math.max(Lx,y+xup));
   const z=cz>0?(b>0?Uz:Math.min(Uz,y-zdn)):(b<0?Lz:Math.max(Lz,y+zup));
   return cx*x+cy*y+cz*z;
  };
  best=Math.max(best,val(lo),val(hi));
  if(tx>=lo&&tx<=hi)best=Math.max(best,val(tx));
  if(tz>=lo&&tz<=hi)best=Math.max(best,val(tz));
 }
 }}
 return best;
}
function fast(){
 const K=8192, M=8,H=36,W=37,nn=W*W*W*512;
 const p=[],pp=new Uint8Array(90000);
 for(let n=2;p.length<K+2;n++)if(!pp[n]){p.push(n);for(let j=n*n;j<pp.length;j+=n)pp[j]=1;}
 const a=Int16Array.from(p.slice(2).map((v,i)=>(v-p[i+1])/2));
 const rows=[Uint8Array.from(a,v=>v&7)], actual=a.slice();
 for(let k=1;k<K;k++){const c=new Uint8Array(K-k);for(let i=0;i<c.length;i++){actual[i]=Math.abs(actual[i]-actual[i+1]);c[i]=actual[i]&7;}rows.push(c);}
 const cache=new Int8Array(nn).fill(-127), sourceCache=new Int8Array(nn).fill(-127);
 let fresh=0, calls=0, cells=0, margin=0;
 const cap=Int16Array.from(a,v=>H-((H-v)&7));
 const E=new Int16Array(K).fill(30000);
 for(let t=K-1;t>=1;t--){const r=rows[t],s=rows[t-1];
 E[0]=Math.min(E[0],Math.floor((1-r[0])/8));let prev=30000;
 for(let i=0;i<r.length;i++){
 const v=E[i],l=s[i],u=s[i+1],c=r[i];
 E[i]=Math.min(prev,((l-u)&7)===c?v+(c+u-l)/8:30000);
 prev=((u-l)&7)===c?v+(c+l-u)/8:30000;
 }E[r.length]=prev;
 }
 const source=new Set(), required=[];
 for(let i=0;i<K;i++)if((cap[i]>>3)>E[i]){source.add(i);required.push(i);}
 if(required.length!==222)throw Error("starting bank "+required.length);
 function verify(set, detailed=false){
  calls++;
  let A=Int16Array.from(cap,(v,i)=>set.has(i)?a[i]:v),B=new Int16Array(K),C=new Int16Array(K), wall=0,last=0;
  let reset=0,max64=0;
  for(let t=1;t<K;t++){
   let peak=0;
   const r=rows[t],s=rows[t-1],base=rows[t-2],cacheUse=t===2?sourceCache:cache,len=r.length;
   for(let i=0;i<len;i++){
    const l=s[i],u=s[i+1],c=r[i],v=A[i],w=A[i+1];
    let z=Math.max(((l-u)&7)===c?v-(t===1?(u||8):u):-1,
                   ((u-l)&7)===c?w-(t===1?(l||8):l):-1);
    if(t>1&&z>c){
     const U=B[i],V=B[i+1],W0=B[i+2],key=(((U*W+V)*W+W0)<<9)|(l<<6)|(u<<3)|c;
     let b=cacheUse[key];
     if(b===-127){
      const x=base[i],y=base[i+1],q=base[i+2];
      b=diamond(8,x,y,q,l,u,c,t===2?(x||8):x,U,t===2?(y||8):y,V,t===2?(q||8):q,W0);
      cacheUse[key]=b;fresh++;
     }
     if(b<z)z=b;
    }
    if(z<0)throw Error("infeasible "+[t,i,z]);
    C[i]=z;if(z>peak)peak=z;
   }
   if(t===64)max64=peak;if(peak<=1&&!reset)reset=t;
   cells+=len;
   if(C[0]>1){wall++;if(!last)last=t;if(!detailed)return {ok:false,wall,last};}
   const d=A;A=C;C=B;B=d;
  }
  return {ok:wall===0,wall,last,reset,max64};
 }
 if(!verify(source).ok)throw Error("baseline");
 const common=verify(new Set(),true);
 const removals=[];
 function remove(r){
  if(!r.length)return;
  for(const i of r)source.delete(i);
  const ok=verify(source).ok;
  if(ok){removals.push(...r);return;}
  for(const i of r)source.add(i);
  if(r.length===1)return;
  const m=r.length>>1;remove(r.slice(0,m));remove(r.slice(m));
 }
 const named=[0,1,2,7,19,38,66,203,204,664,1942];
 source.clear();for(const i of named)source.add(i);
 const entry=named.map(i=>a[i]);
 if(entry.join()!=="1,1,2,3,3,3,5,9,1,7,14"||p[1]!==3||p[4]!==11||p[68]!==347)throw Error("anchor and source receipt");
 const totals=a.slice(0,67).reduce((s,x)=>s+((x&7)||8),0);
 if(totals!==172||totals!==(p[68]-p[1])/2)throw Error("larger anchor");
 const expected=[1,1,2,8,26,61,96,262,262,934,2676];
 for(let k=0;k<named.length;k++){
  const i=named[k];source.delete(i);const v=verify(source);source.add(i);
  if(v.ok||v.last!==expected[k])throw Error("inclusion minimality");
 }
 const certificate=verify(source);if(!certificate.ok||certificate.reset!==3070||certificate.max64!==25)throw Error("end or binary reset");
 source.delete(204);cap[204]=9;
 if(!verify(source).ok)throw Error("three-anchor split");
 source.add(204);cap[204]=H-((H-a[204])&7);
 const all=new Set(a.keys()), intervals=[[0,1,1],[1,2,1],[2,3,2],[3,14,8],[135,434,547]];
 for(const [l,h,depth] of intervals){
  for(let i=l;i<h;i++)all.delete(i);
  const miss=verify(all);
  for(let i=l;i<h;i++)all.add(i);
  if(miss.ok||miss.last!==depth)throw Error("disjoint lower bound");
 }
 const used=[...source].sort((a,b)=>a-b);
 // A failed removal remains failed as every later test only enlarges the source box.
 return {K,end:p.at(-1),common,used,removed:removals.length, calls,fresh,cells};
}
const result=fast();
if(result.end!==84053||result.common.wall!==4589||
   result.used.join()!=="0,1,2,7,19,38,66,203,204,664,1942")throw Error("fixed certificate");
```
