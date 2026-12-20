# Exact row 110 from only raw bands and 18 prime tests, with zero raw queries

For the first **262,144** normalized half-gap bands beginning at prime 3, keep the usual four-wide bin and parity (1 and 2 exact). Test divisibility of reconstructed positions by all odd primes through 47 and by **67, 71, 761, 1223**. **No exact half-gap query, no supplied seed parity, no interior checkpoint prime, and no supplied final endpoint** are needed. Every surviving tape has the identical integer row 110, the earlier leading wall is safe, and row 112 is entirely binary.

The computation is an exact universal check on this finite band tape. It does not use an assumed promise that alternate completions contain genuine consecutive primes. The band tape in the replay is generated from the prime prefix as a fixture, then the certifier receives only the band lower endpoints plus the panel. In particular its reconstructed reference **differs at 6,491 prime positions from the actual tape**, so the acquisition does not secretly supply the true raw magnitudes. There are between 2^12,219 and 2^12,220 complete wheel-compatible paths, despite exact agreement at the seed.

## Keeping all compositions, not a bounded number of raw edits

First choose any complete reference path by a forward position wheel and backtracking one incoming edge at each visited position. The width of a layer is at most four. Relative to that reference, each allowable alternative differs by half-gap increments of ±2, and each primitive excursion is the sequence between leaving and first returning to displacement zero. As in [the single-excursion census](https://github.com/eliottcassidy2000/math/blob/c5a3c8d35a9969fc98d2afc50a2204879dcb895f/research/erdos-gilbreath-row110-all-primitive-wheel-excursions-mod3-5.md), scan all displacement histories including every start and return. At the end there are **13,023 closed primitive paths and no unclosed paths**. Identical endpoints are thus a consequence of this wheel on this tape, not an input. Any compatible collection of primitives concatenates to a valid full path, since each primitive restores the reference position before another begins.

The composition proof uses a one-sided live frontier, inspired by [Heraclitus's eight-gap bank](https://github.com/eliottcassidy2000/math/blob/f8651349f3fd4f0d5a247b80c67cb445d0f87ee7/research/heraclitus-gilbreath-row110-one-sided-live-frontier-eight-gap-bank.md). In a partially assembled group, replay every compatible selection of primitive paths. For each such replay and each row before it rejoins the reference, record the rightmost changed cell r(t). A future raw edit starting at j cannot interact with this group if j ≥ max_t(r(t)+t+2): its leftmost possible effect at row t is j−t, at least two positions from the rightmost changed cell. Include the raw row in this bound. Each gate then reads a discrepancy from at most one group. This proves separation by induction, even when a group includes many overlapping candidate intervals. Within a group only spatially disjoint primitives may be selected together, and every such selection is evaluated rather than treated as independent scalar maxima.

Read candidates in order of starting address and enlarge a group whenever the next start falls short of its current frontier. Closing a group leaves a valid separator against every later group. The exact replay closes **6,249 groups**, checks **80,933 nonempty selections within groups**, and never needs more than 6,912 choices (including the empty choice) in one group. Each inspected selection is identical to the reference by depth 110 and leaves the earlier wall safe. The product of group choice counts counts full compatible tapes; no global enumeration of that product is needed.

This completes a finite forward certification from the stated coarse data. The four extra primes are the panel supplied by [the rooted two- and four-edit investigations](https://github.com/eliottcassidy2000/abstract-structures/blob/6934b3ebbe7a7de4080013393c8bad38e0469c85/abstract-concepts/gilbreath-row110-global-four-edit-wheel-certificate.md); here the edit limit is removed. The zero-query result uses four more moduli than [the linked-wheel acquisition through 47](https://github.com/eliottcassidy2000/math/blob/1239eab974f3d98f9a45d31f5b04348d96614ac6/research/gilbreath-row110-linked-wheel-online-acquisition.md). It says nothing yet about whether such separators and a shallow binary row recur indefinitely.

```js

const N=262144,D=110,F=new Uint8Array(4000001),p=[];
for(let v=2;v<F.length&&p.length<N+2;v++)if(!F[v]){p.push(v);for(let z=v*v;z<F.length;z+=v)F[z]=1;}
const low=Uint8Array.from({length:N},(_,i)=>{const x=(p[i+2]-p[i+1])/2;return x<3?x:3+4*Math.floor((x-3)/4)+((x-3)&1);});
function wheelPath(bands,Q){
 let cur=[3],layers=[],maxWidth=1;
 for(const l of bands){
  const next=new Map();
  for(const a of cur)for(const b of l<3?[l]:[l,l+2]){
   const z=a+2*b;
   if(Q.every(q=>z===q||z%q)&&!next.has(z))next.set(z,a);
  }
  if(!next.size)throw Error("no path");
  layers.push(Int32Array.from([...next].flat()));cur=[...next.keys()];maxWidth=Math.max(maxWidth,cur.length);
 }
 let z=cur[0];const r=new Int32Array(bands.length+2);r[0]=2;r[r.length-1]=z;
 for(let i=bands.length-1;i>=0;i--){
  const q=layers[i];let k=0;while(q[k]!==z)k+=2;
  z=q[k+1];r[i+1]=z;
 }
 return {r,maxWidth};
}

function certify(low,Q){
 const N=low.length,D=110,nom=wheelPath(low,Q),p=nom.r;
const R=[Uint8Array.from({length:N},(_,i)=>(p[i+2]-p[i+1])/2)];
for(let t=1;t<=D;t++){let a=R[t-1];R.push(Uint8Array.from({length:a.length-1},(_,i)=>Math.abs(a[i]-a[i+1])));}

const delta=x=>x<3?0:((Math.floor((x-3)/2)&1)?-2:2),d=Int8Array.from(R[0],delta);

let active=[],maxActive=0,maxShift=0,maxSpan=0,closed=0;
const counts={},pieces=[];
function allowed(i,H){const v=p[i+2]+4*H;return Q.every(q=>v===q||v%q);}
for(let i=0;i<N;i++){
 const next=[],s=d[i]/2;
 for(const {H,edits} of active){
  if(allowed(i,H))next.push({H,edits});
  if(s){
   const k=H+s;
   if(k&&allowed(i,k))next.push({H:k,edits});
   if(k&&allowed(i,k))next.at(-1).edits=[...edits,i];
   if(!k){
    const n=edits.length+1;counts[n]=(counts[n]??0)+1;maxSpan=Math.max(maxSpan,i-edits[0]);closed++;
    pieces.push([...edits,i]);
   }
  }
 }
 if(s&&allowed(i,s))next.push({H:s,edits:[i]});
 active=next;maxActive=Math.max(maxActive,active.length);for(const r of active)maxShift=Math.max(maxShift,Math.abs(r.H));
 if(active.length>200000)throw Error("too many");
}


pieces.sort((a,b)=>a[0]-b[0]||a.at(-1)-b.at(-1));
let ways=1n,groups=0,total=0,maxOpts=0,maxGroup=0,maxLife=0,which=null,stats={},fail=null,failType=null;
function replay(edits){
 let a=edits[0],b=edits.at(-1),right=b+2;
 const v=new Int16Array(D+b-a+2),w=v.slice();
 v.set(R[0].subarray(a,b+1));for(const j of edits)v[j-a]+=d[j];
 for(let t=1;t<=D;t++){
  const L=Math.max(0,a-1),U=Math.min(b,N-t-1),A=R[t-1],B=R[t];let l=U+1,r=L-1;
  for(let z=L;z<=U;z++){
   const x=z>=a?v[z-a]:A[z],y=z+1<=b?v[z+1-a]:A[z+1],q=Math.abs(x-y);
   w[z-L]=q;if(q!==B[z]){if(l>U)l=z;r=z;if(z===0&&q>1){failType=["wall",t,q];return null;}}
  }
  if(r<l){maxLife=Math.max(maxLife,t);return right;}
  right=Math.max(right,r+t+2);v.set(w.subarray(l-L,r-L+1));a=l;b=r;
 }
 failType=["seed",a,b,[...v.subarray(0,b-a+1)]];
 return null;
}
for(let k=0;k<pieces.length;){
 let opts=[[]],j=k,bar=pieces[k][0]+1;
 while(j<pieces.length&&pieces[j][0]<bar){
  const q=pieces[j++],old=opts.length;
  for(let r=0;r<old;r++){
   const u=opts[r];if(u.length&&u.at(-1)>=q[0])continue;
   const v=u.concat(q),end=replay(v);if(end===null){fail=v;break;}
   opts.push(v);bar=Math.max(bar,end);
  }
  if(fail)break;
  if(opts.length>50000){failType=["oversize",k,j,bar];break;}
 }
 if(fail||failType)break;
 const width=j-k;stats[width]=(stats[width]??0)+1;
 if(opts.length>maxOpts)which=[k,j,bar,pieces[k]];
 maxOpts=Math.max(maxOpts,opts.length);maxGroup=Math.max(maxGroup,width);
 total+=opts.length-1;ways*=BigInt(opts.length);groups++;k=j;
}

 if(fail||failType||active.length)throw Error(JSON.stringify({fail,failType,open:active.length}));
 if(R.some(a=>a[0]>1)||R[D].some((v,i)=>v>((i&1)?1:2)))throw Error("wall or seed");
 let C=R[D];for(let j=0;j<2;j++)C=C.slice(1).map((v,i)=>Math.abs(v-C[i]));
 if(C.some(x=>x>1))throw Error("reset");
 return {N,closed,groups,total,maxOpts,maxGroup,maxLife,maxWidth:nom.maxWidth,last:p.at(-1),bits:ways.toString(2).length,seed:R[D],path:p};
}
const Q=[3,5,7,11,13,17,19,23,29,31,37,41,43,47,67,71,761,1223],v=certify(low,Q);
let moved=0;for(let i=1;i<p.length;i++)moved+=+(p[i]!==v.path[i]);
if(v.N!==262144||v.closed!==13023||v.groups!==6249||v.total!==80933||v.maxOpts!==6912||v.maxGroup!==14||v.maxLife!==110||
   v.maxWidth!==4||v.last!==3681151||moved!==6491)throw Error("census");
console.log({moved,bits:v.bits,groups:v.groups,localCases:v.total,maxChoices:v.maxOpts});

```
