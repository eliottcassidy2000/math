# A missing report raises the shortest optimal two-round opening from three to six

Fix the four pinned sharp shift-15 CRT completions, 561 common reserve primes, four actual lost buckets, two wrong flag reports, one located missing flag report, and no physical rereads. The missing report is charged as a read. The [unrestricted adaptive budget is 12](https://github.com/eliottcassidy2000/math/blob/665576110c0afdb183f50e2073a28238431c183c/research/gilbreath-shift-fifteen-false-flags-and-located-report-erasures.md). **Two batches attain 12, but the first batch must have at least six flags.** The unique six-flag opening reads all three guards at site 64 and all three at site 70. With no missing report, the [unique shortest optimum](https://github.com/eliottcassidy2000/math/blob/476dfa12e2373ecd7c172fb4a274d9635e0fd790/research/gilbreath-shift-fifteen-two-round-flag-frontier.md) opens with site 70 alone.

| 561-prime profile | First-batch sizes attaining 12 | Number of grouped openings |
|---|---|---|
| (1,0,2,2,3,3,4,4,4,2) | 9 | 1 |
| (2,0,2,1,3,3,4,4,4,2) | 6,7,8,9,10 | 1,3,4,3,1 |

The longer opening in the first profile consists of 11, 31, the one guard at site 13, and all six guards at 64 and 70. The profiles are exhaustive by the [two-wrong-flag census](https://github.com/eliottcassidy2000/math/blob/2e6fcef1370cdbc0cfda7006b5b22f257f07118c/research/gilbreath-shift-fifteen-joint-two-false-flag-frontier.md); surviving one additional missing report cannot make any previously infeasible bank feasible. The guarantee does not extend to two missing reports or to endpoint primality.

## How to decode and certify optimality

List every first batch by its multiplicities of equal truth columns, keeping the physical copies distinct. Consider no missing report in the first batch, and separately a missing report in each selected column type. In the latter case subtract that slot from the first report, but still spend it from stock. Generate reachable first reports and record each world's remaining lie budget (exclude a world when its first-batch Hamming distance exceeds two). Constant queries can be simulated with a truthful, nonmissing reply and cannot shorten the optimum.

The [pair-obstruction census](https://github.com/eliottcassidy2000/math/blob/39eabe432499df57f5a983f114b95f57f3ec1af5/research/weil-gilbreath-four-class-flags-pair-obstructions-and-six-bank-factorization.md) says every set of dangerous worlds killing all classes has a conflicting pair, and the replay verifies this property again for both profiles. A second batch is valid iff each remaining conflicting pair at budgets l₁,l₂ differs in at least l₁+l₂+1 chosen positions, plus one if the erasure was not already used. Necessity and sufficiency follow because two binary balls intersect exactly when their radii sum to at least their distance, and a missing report can remove at most one disagreement. For each first report choose a minimum second batch by checking those inequalities. Then output a class killed by no still-possible world.

The longer opening moves two types of flag into the first batch before the adversary chooses where to withhold a report. This is a measured latency effect, not a conjecture about primes. The [pentagon/Petersen read experiment](https://github.com/eliottcassidy2000/math/blob/3c93901903d0352656f87677585f674bdd05b78c/research/moore-cycle-to-petersen-one-fault-cut-checks.md) motivates comparing what is gained by early pooling. The [CRT fractional-vs-physical atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/460cc4514b8d8a6e6436a6096c92ce9a8d20eb04/concepts/guarded-computation/crt-bucket-fractional-versus-single-start.md) motivates protecting physical multiplicities; here identical columns cannot stand in for a consumed slot. The [64-motif observer](https://github.com/eliottcassidy2000/math/blob/a61167ff525b92e2a21e1dbb29e38dbc002fe974/research/gilbreath-motif-read-budgets-without-trusted-count.md) motivates recording separately what is known about the report location and what is known about its value.

## Exact replay

Synthetic labels encode reserve slots as `10000+100*site_index+slot_index` with zero-based indices in the source census.

```js
const data=[{"groups":[[5,17,10900,10901],[11,31,10000],[10500,10501,10502],[10400,10401,10402],[41,10200,10201],[3]],"worlds":[[3,11,31,10000],[3,10500,10501,10502],[5,17,10900,10901],[3,10400,10401,10402],[3,41,10200,10201]],"fail":[7,3,5,14,12]},{"groups":[[10500,10501,10502],[17,10900,10901],[10400,10401,10402],[41,10200,10201],[11,10300],[3],[5]],"worlds":[[3,5,11,10300],[3,10500,10501,10502],[5,17,10900,10901],[3,10400,10401,10402],[3,41,10200,10201]],"fail":[13,3,5,14,12]}]; const FIX=16;

function rounds(R,t=2){
 const {groups,worlds,fail}=R,M=groups.map(g=>worlds.reduce((m,S,i)=>m|(S.includes(g[0])?1<<i:0),0)),A=groups.map(g=>g.length);
 function* pick(a,k,i=0,q=[]){if(i===a.length){if(!k)yield q.slice();return;}for(let n=0;n<=Math.min(a[i],k);n++){q.push(n);yield*pick(a,k-n,i+1,q);q.pop();}}
 function balls(m,dist,visit){
  for(let i=0;i<worlds.length;i++){
   if(dist[i]>t)continue;
   let w=m.reduce((x,b,j)=>x|((b>>i&1)<<j),0);
   function go(start,k,x){if(visit(x,i,k)===false)return false;if(k<t-dist[i])for(let j=start;j<m.length;j++)if(!go(j+1,k+1,x^(1<<j)))return false;return true;}
   if(!go(0,0,w))return false;
  }
  return true;
 }
 const expand=a=>a.flatMap((n,i)=>Array(n).fill(M[i]));
 const zero=worlds.map(()=>0);
 const pairs=worlds.flatMap((_,i)=>worlds.flatMap((_,j)=>j>i&&(fail[i]|fail[j])===15?[[i,j,M.map(m=>((m>>i)^(m>>j))&1)]]:[])); for(let S=1;S<1<<worlds.length;S++){const f=fail.reduce((a,x,i)=>S>>i&1?a|x:a,0);if(f===15&&!pairs.some(([i,j])=>(S>>i&1)&&(S>>j&1)))throw Error("nonpair conflict");}
function good(a,d,e){return pairs.every(([i,j,v])=>d[i]>t||d[j]>t||a.reduce((s,x,k)=>s+x*v[k],0)>2*t-d[i]-d[j]+e);}
 const memo=new Map();
 function tail(a,d,cap,e){
  const key=a+'|'+d+'|'+cap+'|'+e;if(memo.has(key))return memo.get(key);
  for(let k=0;k<=cap;k++)for(const b of pick(a,k))if(good(b,d,e)){const z=[k,b];memo.set(key,z);return z;}
  memo.set(key,null);return null;
 }
 const N=A.reduce((a,b)=>a+b,0), out=[];
 for(let n=0;n<=FIX;n++){
   let best=FIX+1,sol=[];
   for(const a of pick(A,n)){
     const remaining=A.map((x,i)=>x-a[i]);let max=0, valid=true;for(let i=-1;i<a.length;i++){if(i>=0&&!a[i])continue;const e=i<0?1:0,h=new Map(),m=expand(a.map((x,j)=>x-(i===j)));
     balls(m,zero,(x,i,k)=>{if(!h.has(x))h.set(x,worlds.map(()=>t+1));h.get(x)[i]=k;});
     const ds=[...new Map([...h.values()].map(d=>[d.join(),d])).values()].filter(d=>d.reduce((f,k,i)=>k<=t?f|fail[i]:f,0)===15).sort((a,b)=>a.reduce((s,x)=>s+x,0)-b.reduce((s,x)=>s+x,0));
     for(const d of ds){const z=tail(remaining,d,best-n,e);if(!z){valid=false;break;}max=Math.max(max,z[0]);}if(!valid)break;}
     if(valid&&n+max<=best){if(n+max<best){best=n+max;sol=[];}sol.push(a);}
   }
   out.push({n,best,sol});
 }
 return out;
}
const out=data.map(r=>rounds(r));
if(JSON.stringify(out.map(L=>L.filter(x=>x.best===12).map(x=>[x.n,x.sol.length])))!=='[[[9,1]],[[6,1],[7,3],[8,4],[9,3],[10,1]]]')throw Error("opening spectrum");
if(JSON.stringify(out[1][6].sol)!=='[[3,0,3,0,0,0,0]]')throw Error("shortest opening");
```
