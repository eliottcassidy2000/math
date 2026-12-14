# Adding 29 splits the mixed-triangle bridge and repeat thresholds

On the wheel through 29, the ten marked depth-37 templates have these exact strip capacities. Distances and caps in the table are **physical prime gaps**.

| Physical gap cap | Mixed capacity | Five-hot family only | Two-hot family only |
|---:|---:|---:|---:|
| at most 34 | 1 | 1 | 1 |
| 36, 38, or 40 | 2 | 1 | 1 |
| 42 | 8 | 6 | 3 |
| 44 | 32 | 18 | 14 |
| 46 and above | unbounded | unbounded | unbounded |

A capacity of one for a very small cap means at most one; below a family's minimum internal gap, no template of that family fits. From cap 18 through 34 both families have compatible single placements. In particular the exact repeat threshold increases from 40 [on the wheel through 23](https://github.com/eliottcassidy2000/math/commit/9f7cc0c02b52ae440f9221f2bed73ff1e2381f10) to 46 through 29, while the first mixed bridge still opens at 36. Only two phase edges open at that first cap. This gives upper bounds for actual-prime strips above 29; the constructions attaining these capacities use wheel units, not verified prime sequences. The templates and all intervening gaps may not describe other Gilbreath defects.

## A one-wheel scan, not 29 separate scans

In half-coordinates the old wheel has no gap bigger than 20. Adding the prime 29 deletes only isolated old sites: two consecutive old sites cannot both be divisible by 29, since their positive gap is smaller than 29. Removing an isolated center merges just its two old neighboring gaps. An old site x in the base period Q is deleted in precisely the lift k satisfying x+kQ=0 mod 29. So a single scan on the old wheel scores (i) ordinary gaps in each arc cut by old template endpoints and (ii) merged gaps indexed by their center's arc and deletion lift. The length of a merged gap is the distance from the center's predecessor to its successor. The center at the wrap is scored using its neighboring sites on both sides. Good endpoint lifts survive 29, so a query with those endpoints can never cut through a merged gap. Thus indexing by the center's arc is exact even if an intermediate cutpoint is deleted.

A bridge between fixed marked windows must cross every gap between surviving wheel units in its spacer. Taking all units between the endpoints attains their maximum. The earliest positive placement of the next template phase minimizes the bottleneck, since moving to a later lift contains that earlier bridge interval. Enumerating 72 legal typed placements and their 5,184 ordered phase bridges gives counts 2, 8, 245, 1,447, 3,482 at half-gap bottlenecks 18, 20, 21, 22, 23 respectively (no 19). Join the directed edges under the specified cap. An acyclic graph gives its maximum number of marked windows by longest path; a directed cycle gives arbitrarily many, since every edge is lifted forward and endpoints agree. Filtering vertices by family gives the two single-family columns. The cycle at half-gap cap 23 is also immediate: every wheel unit can be used and any one template can be repeated each full period. Enumeration uses the old no-overlap result, retained under stronger wheel constraints.

The direct segmented-sieve check tests every ordered bridge shorter than 15 million half-units (ten, including both cap-36 edges), independently of the arc bookkeeping.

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
for(let k=0;k<Q;k+=q)for(const a of ok5){let x=k+a;if(x%17&&x%19&&x%23)put(x);}
put(Q+1); // center Q+1 is handled as center 1 in the next old-wheel lift.
let u=2;while(!primes.every(v=>u%v))u++;
seg[0].at[mod(-inv,p)]=Math.max(seg[0].at[mod(-inv,p)],Q+u-before);
const global=Math.max(...seg.flatMap(s=>[s.base,...s.at]));
const MM=M.flatMap(m=>Array.from({length:p},(_,k)=>({...m,k,xx:m.x+k*Q,ee:m.end+k*Q})).filter(z=>steps(W[z.id]).every(t=>(z.xx+t)%p)));
function peak(a,b){
 let B=b.xx;if(B<=a.ee)B+=p*Q;
 let x=a.ee, k=Math.floor((x-1)/Q), best=Math.max(a.cap,b.cap);
 while(x<B){const s=seg.find(s=>s.x===x-k*Q);if(!s)throw [x,k,B];best=Math.max(best,s.base,s.at[k%p]);x=s.y+k*Q;if(s.y===Q+1)k++;}
 if(x!==B)throw [a,b,x,B];return best;
}
const hist={};let Ed=[];
for(let i=0;i<MM.length;i++)for(let j=0;j<MM.length;j++){let h=peak(MM[i],MM[j]);hist[h]=(hist[h]??0)+1;Ed.push([i,j,h]);}
function stats(h,where){const arr=MM.map(()=>[]),d=MM.map(()=>0);let V=MM.map((_,i)=>i).filter(where);for(const [i,j,v] of Ed)if(v<=h&&where(i)&&where(j)){arr[i].push(j);d[j]++;}const len=MM.map(()=>1),q=V.filter(i=>!d[i]);let head=0;while(head<q.length){const i=q[head++];for(let j of arr[i]){len[j]=Math.max(len[j],len[i]+1);if(--d[j]===0)q.push(j);}}return q.length!==V.length?"cycle":Math.max(...V.map(i=>len[i]));}
const ss=Array.from({length:global-16},(_,i)=>[i+17,stats(i+17,()=>true),stats(i+17,j=>MM[j].id<6),stats(i+17,j=>MM[j].id>=6)]);

const want=[[17,1,1,1],[18,2,1,1],[19,2,1,1],[20,2,1,1],[21,8,6,3],[22,32,18,14],[23,"cycle","cycle","cycle"]];
if(n!==36495360||MM.length!==72||global!==23||JSON.stringify(ss)!==JSON.stringify(want)||JSON.stringify(hist)!=='{"18":2,"20":8,"21":245,"22":1447,"23":3482}')throw Error("wheel-29 table");
let checked=0;for(const [i,j,h] of Ed){
 const a=MM[i],b=MM[j],end=b.xx+(b.xx>a.ee?0:p*Q),L=end-a.ee;
 if(L>=15000000)continue;
 let last=a.ee,best=0;const mask=new Uint8Array(L+1);
 for(const v of [...primes,p])for(let k=(v-a.ee%v)%v;k<=L;k+=v)mask[k]=1;
 for(let k=1;k<=L;k++)if(!mask[k]){const x=a.ee+k;best=Math.max(best,x-last);last=x;}
 if(last!==end||best!==h)throw Error("direct bridge mismatch");checked++;
}
if(checked!==10)throw Error("direct bridge count");
```
