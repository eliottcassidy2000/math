# Exact mixed-transition thresholds through wheel prime 31

Applying an exact two-prime update to [the wheel through 29](https://github.com/eliottcassidy2000/math/commit/03b5c043f96ae48c5d5b7cee1bb24f986b04d87c) gives **40** as the first mixed bridge cap (was 36), and **58** as the first cap allowing indefinite repetition (was 46). Here every stated cap is a physical prime gap. The ten templates are the same six five-hot and four two-hot words from [the wheel-through-23 calculation](https://github.com/eliottcassidy2000/math/commit/9f7cc0c02b52ae440f9221f2bed73ff1e2381f10).

| Cap | Mixed strip | Five-hot alone | Two-hot alone |
|---:|---:|---:|---:|
| ≤38 | 1 | 1 | 1 |
| 40 | 2 | 1 | 1 |
| 42 | 2 | 2 | 1 |
| 44 | 2 | 2 | 2 |
| 46 | 2 | 2 | 2 |
| 48 | 3 | 2 | 2 |
| 50 | 9 | 5 | 5 |
| 52 | 9 | 6 | 5 |
| 54 | 48 | 30 | 18 |
| 56 | 136 | 76 | 60 |
| ≥58 | unbounded | unbounded | unbounded |

At sufficiently low caps a single template may itself be too tall; the first row states an upper bound of one, attained once the internal cap fits. For actual prime strips above 31 these are upper bounds, whereas the chains and repetition attaining them are on the fixed finite wheel. There is no global hot quota on the spacer and no claim for unnamed defects or the prime-3 apex.

## Two isolated deletions seen in the original wheel

Let Q be the period of the base wheel through 23. That wheel's maximum half-gap is 20, so 29 deletes only isolated base units. The exact resulting maximum is 23, so 31 likewise deletes only isolated units of the wheel through 29. Rather than scan the enlarged 100,281,245,065-position wheel, read five consecutive units a,b,x,y,z in the original wheel. At a lift where x survives 29 but is deleted by 31, the two adjacent surviving neighbors around it are selected from {a,b} and {y,z}. If b is deleted, a must survive, and similarly for y and z. The three 29-lift residues deciding whether b,x,y are deleted are determined by b+kQ, x+kQ, y+kQ modulo 29. The 31-lift deleting x is unique modulo 31. Match these lift coordinates by CRT and score the merged gap at the old arc containing x. Ignore any newly merged gap below 18: the smallest old bridge cap was already 18. Retain the old gap maxima (deleting units cannot decrease a bridge bottleneck). Old endpoints that are used for a query survive both primes, so no clipped merge can be counted outside its query.

A doubled array of arc maxima over the complete lift period supports exact interval maxima between template endpoints, including wrap. Use the first positive lift of the next typed template, giving a directed bottleneck graph. The 326 typed placements give 106,276 directed phase pairs. Four bridges attain half-gap bottleneck 20; a direct segmented sieve independently verifies all six bridges shorter than 12 million half-units, including these four. Acyclic longest paths give finite capacities; cycles permit periodic repetition, and the wheel maximum half-gap 29 makes a self-repeat available. This is an updated graph calculation, separate from counting actual prime motifs.

## Replay
```js
const W=["01012021012232212340134343210123210542","01012021012232216120134343210123210542","01012021012232212520134343210123210542","24501232101234343104321223221012021010","24501232101234343102161223221012021010","24501232101234343102521223221012021010","01013212232221202108701231012322212312","21013212232221202108701231012322212312","21321222321013210780120212223221231010","21321222321013210780120212223221231012"];
const primes=[3,5,7,11,13,17,19,23], Q=primes.reduce((a,b)=>a*b,1), q=15015;
const steps=w=>[...w].reduce((a,g)=>a.concat(a.at(-1)+1+Number(g)),[0]);
const M=W.flatMap((w,id)=>{
 const z=steps(w);let r=[0],m=1;
 for(const p of primes){
  const veto=new Set(z.map(a=>(p-a%p)%p));
  r=r.flatMap(j=>Array.from({length:p},(_,k)=>j+k*m).filter(x=>!veto.has(x%p)));m*=p;
 }
 return r.map(x=>({id,x,end:x+z.at(-1),cap:Math.max(...[...w].map(g=>1+Number(g)))}));
}).sort((a,b)=>a.x-b.x);

const mod=(x,p)=>(x%p+p)%p;
const p=29, inv=Array.from({length:p},(_,i)=>i).find(i=>mod(i*Q,p)===1);
const cuts=[...new Set([1,Q+1,...M.flatMap(m=>[m.x,m.end])])].sort((a,b)=>a-b);
const seg=cuts.slice(1).map((y,i)=>({x:cuts[i],y,base:0,at:new Uint8Array(p)}));
const ok5=Array.from({length:q},(_,i)=>i).filter(x=>[3,5,7,11,13].every(p=>x%p));
let last=1,before=-1,bi=0,mi=0,n=0;
function put(x){
 if(x<=1)return;
 while(x>seg[bi].y)bi++;
 seg[bi].base=Math.max(seg[bi].base,x-last);
 if(before>=0){while(last>=seg[mi].y)mi++;const k=mod(-last*inv,p);seg[mi].at[k]=Math.max(seg[mi].at[k],x-before);}
 before=last;last=x;n++;
}

const p2=31, nLift=p*p2, TQ=Q*nLift, i2=Array.from({length:p2},(_,i)=>i).find(i=>mod(i*Q,p2)===1), L=seg.length;
const matrices=seg.map(()=>new Uint8Array(nLift)), bankCRT=Array.from({length:p2},(_,j)=>Array.from({length:p},(_,i)=>i+p*mod((j-i)*15,p2))); // 29^{-1} mod 31 = 15
let centerSeg=0;
function put31(a,b,x,y,z){
 while(centerSeg+1<L&&x>=seg[centerSeg].y)centerSeg++;
 const db=mod(-b*inv,p),dx=mod(-x*inv,p),dy=mod(-y*inv,p);
 const k2=mod(-x*i2,p2), row=bankCRT[k2], m=matrices[centerSeg];
 if(z-b>0){
  const g0=y-b;
  if(g0>=18)for(let j=0;j<p;j++)if(j!==db&&j!==dx&&j!==dy&&g0>m[row[j]])m[row[j]]=g0;
  const gl=(db===dy?z:y)-a;if(gl>m[row[db]])m[row[db]]=gl;
  if(db!==dy){const gr=z-b;if(gr>m[row[dy]])m[row[dy]]=gr;}
 }
}
const ok=x=>primes.every(r=>x%r);let prev=0;while(!ok(prev))prev--;let oldprev=prev-1;while(!ok(oldprev))oldprev--;
let ring=[oldprev,prev];const feed=x=>{ring.push(x);if(ring.length===5){put31(...ring);ring.shift();}};
for(let k=0;k<Q;k+=q)for(const a of ok5){const x=k+a;if(x%17&&x%19&&x%23){feed(x);put(x);}}
let u=2;while(!ok(u))u++;
feed(Q+1);feed(Q+u);put(Q+1);
seg[0].at[mod(-inv,p)]=Math.max(seg[0].at[mod(-inv,p)],Q+u-before);
const oldHi=Math.max(...seg.flatMap(s=>[s.base,...s.at]));
if(oldHi!==23||oldHi>=p2)throw oldHi;
const widths=Uint8Array.from({length:nLift*L},(_,i)=>{const k=Math.floor(i/L),j=i%L,s=seg[j];return Math.max(s.base,s.at[k%p],matrices[j][k]);});
const global=Math.max(...widths);
const repeat=Uint8Array.from({length:2*widths.length},(_,i)=>widths[i%widths.length]);
const tables=[repeat];for(let s=1;(1<<s)<=repeat.length;s++){const a=tables[s-1],b=new Uint8Array(repeat.length-(1<<s)+1),d=1<<(s-1);for(let i=0;i<b.length;i++)b[i]=Math.max(a[i],a[i+d]);tables.push(b);}
const rmq=(i,j)=>{const len=j-i;if(len<=0)return 0;const s=31-Math.clz32(len),a=tables[s];return Math.max(a[i],a[j-(1<<s)]);};
const cut=new Map(seg.map((a,i)=>[a.x,i]));
function idx(x){const k=Math.floor((x-1)/Q),j=cut.get(x-k*Q);if(j===undefined)throw x;return k*L+j;}
const MM=M.flatMap(m=>Array.from({length:nLift},(_,k)=>({...m,k,xx:m.x+k*Q,ee:m.end+k*Q})).filter(z=>steps(W[z.id]).every(t=>(z.xx+t)%p&&(z.xx+t)%p2)));
const hist={},Ed=[];for(let i=0;i<MM.length;i++)for(let j=0;j<MM.length;j++){const a=MM[i],b=MM[j],s=b.xx+(b.xx>a.ee?0:TQ),h=Math.max(a.cap,b.cap,rmq(idx(a.ee),idx(s)));hist[h]=(hist[h]??0)+1;Ed.push([i,j,h]);}
function stats(h,where){const arr=MM.map(()=>[]),d=MM.map(()=>0);let V=MM.map((_,i)=>i).filter(where);for(const [i,j,v] of Ed)if(v<=h&&where(i)&&where(j)){arr[i].push(j);d[j]++;}const len=MM.map(()=>1),q=V.filter(i=>!d[i]);let head=0;while(head<q.length){const i=q[head++];for(let j of arr[i]){len[j]=Math.max(len[j],len[i]+1);if(--d[j]===0)q.push(j);}}return q.length!==V.length?"cycle":Math.max(...V.map(i=>len[i]));}
const ss=Array.from({length:global-16},(_,i)=>[i+17,stats(i+17,()=>true),stats(i+17,j=>MM[j].id<6),stats(i+17,j=>MM[j].id>=6)]);

if(n!==36495360||MM.length!==326||oldHi!==23||global!==29||JSON.stringify(hist)!=="{\"20\":4,\"21\":8,\"22\":12,\"23\":6,\"24\":109,\"25\":672,\"26\":120,\"27\":6022,\"28\":26162,\"29\":73161}"||JSON.stringify(ss)!=="[[17,1,1,1],[18,1,1,1],[19,1,1,1],[20,2,1,1],[21,2,2,1],[22,2,2,2],[23,2,2,2],[24,3,2,2],[25,9,5,5],[26,9,6,5],[27,48,30,18],[28,136,76,60],[29,\"cycle\",\"cycle\",\"cycle\"]]")throw Error("wheel-31 table");
let direct=0;for(const [i,j,h] of Ed){const a=MM[i],b=MM[j],end=b.xx+(b.xx>a.ee?0:TQ),L=end-a.ee;if(L>=12000000)continue;
 let old=a.ee,hi=0;const mask=new Uint8Array(L+1);for(const v of [...primes,p,p2])for(let k=(v-a.ee%v)%v;k<=L;k+=v)mask[k]=1;
 for(let k=1;k<=L;k++)if(!mask[k]){const x=a.ee+k;hi=Math.max(hi,x-old);old=x;}
 if(old!==end||hi!==h)throw [i,j,h,hi];direct++;
}
if(direct!==6)throw Error("direct count");
```
