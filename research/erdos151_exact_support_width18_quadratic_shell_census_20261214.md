# Eighteen triangle-free, K₂,₃-free sites have at most 44 edges

The exact maximum is **44**, following the [seventeen-site ceiling of 41](https://github.com/eliottcassidy2000/math/commit/61fc086696dfed5da1e104a366c59843c2cf2163). The witness has sixteen degree-five vertices and two degree-four vertices. This continues the [named pair-support chart](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/open-wedge-constraint-matching/seventeen-parent-support-ceiling.md), but is a support density result, not a marked Erdős #151 host theorem.

## Why only two searches are needed

For every root v of degree d, its neighbors are independent. Every other vertex outside the closed neighborhood sees at most two of those neighbors. Counting the resulting length-two paths gives d+Σ_{u~v}deg(u) ≤ 2(n−1)=34. A chart of size 18 with at least 46 edges would have minimum degree at least five by deleting any site and using the order-17 ceiling. The displayed inequality then bounds all degrees by five, a contradiction. At 45 edges the minimum degree is at least four, so all degrees are at most six, and average degree is five. It is therefore either 5-regular or has a degree-six root.

* **5-regular:** the root’s five neighbors contribute twenty shell contacts to twelve sites. Take all ten possible pair labels as a reference. If a pair is missing, its two incidences must be replaced by those two singleton contacts, with unfilled sites labeled empty. There can be zero, one, or two missing pairs; in the last case the pairs meet or are disjoint. These are four charts up to permuting the five parent labels. A shell site with label size c needs exactly 5−c inner edges. Replay: 557, 283, 211 and 229 recursive states, all infeasible.
* **Degree six:** there are eleven shell sites. The [eleven-site ceiling of twenty](https://github.com/eliottcassidy2000/math/commit/822563f3e09e34a349a89dd3ce1dece14ef3ee07) forces s≥19 root-neighborhood incidences to reach 45 edges, and of course s≤22. All possible multisets have (pair, singleton, empty) counts (8,3,0), (9,1,1), (9,2,0), (10,0,1), (10,1,0) or (11,0,0). Choose one pair bank per S₆ orbit and one singleton multiset per stabilizer orbit. Empty and singleton labels may repeat; pair labels may not. The shell needs exactly 39−s edges. Enumerate a site's incident edges to the still-unprocessed sites all at once. Reject a triangle or a third common neighbor at the edge that causes it; remaining degree bounds and remaining allowed-edge counts can only overestimate future capacity. The replay considers 105 pair-bank configurations, 1,105 singleton charts, and 1,354,769 recursive states, with no completion.

This closes the first two widths past Clebsch at 41 and 44. It does not assert that any extremal bank extends to a feasible marked host.

## Complete replay (JavaScript)

```js
const regular=(function(){
 const pairs=Array.from({length:32},(_,i)=>i).filter(i=>i.toString(2).replaceAll("0","").length===2);
 const cases=[[],[3],[3,5],[3,12]].map(M=>{
  const L=pairs.filter(p=>!M.includes(p));
  for(const p of M)for(let i=0;i<5;i++)if(p>>i&1)L.push(1<<i);
  while(L.length<12)L.push(0);return L;
 });
 function check(L,low){
 const A=new Uint32Array(18);
 const add=(i,j)=>{A[i]^=1<<j;A[j]^=1<<i;};
 for(let i=1;i<=5;i++)add(0,i);
 for(let j=0;j<L.length;j++)for(let i=0;i<5;i++)if(L[j]>>i&1)add(i+1,j+6);
 const pc=m=>{let k=0;for(;m;m&=m-1)k++;return k;};
 const need=L.map((_,i)=>(i===low?4:5)-pc(A[i+6]));
 let calls=0,hits=0,solution;
 function go(left){
  calls++;
  if(!left){hits++;solution=Array.from(A);return;}
  let i=-1, cand0, mn=99;
  for(let k=0;k<12;k++)if((left>>k&1)&&need[k]){
   let cand=[];
   for(let j=0;j<12;j++)if(j!==k&&(left>>j&1)&&need[j]&&!(A[k+6]>>>(j+6)&1)&&!(L[k]&L[j])){
    const u=k+6,v=j+6;
    if(A[u]&A[v])continue;
    let ok=true;
    for(let t=0;t<18;t++)if(((A[u]>>t&1)&&pc(A[t]&A[v])>=2)||((A[v]>>t&1)&&pc(A[t]&A[u])>=2)){ok=false;break;}
    if(ok)cand.push(j);
   }
   if(cand.length<need[k])return;
   if(cand.length-need[k]<mn){i=k;cand0=cand;mn=cand.length-need[k];}
  }
  if(i<0){hits++;solution=Array.from(A);return;}
  const req=need[i];const u=i+6;
  function pick(q,k){
   if(hits)return;
   if(!k){need[i]=0;go(left^(1<<i));need[i]=req;return;}
   for(let c=q;c<=cand0.length-k;c++){
    const j=cand0[c],v=j+6;
    if(!need[j]||(A[u]&A[v]))continue;let ok=true;
    for(let t=0;t<18;t++)if(((A[u]>>t&1)&&pc(A[t]&A[v])>=2)||((A[v]>>t&1)&&pc(A[t]&A[u])>=2)){ok=false;break;}
    if(!ok)continue;
    add(u,v);need[j]--;pick(c+1,k-1);need[j]++;add(u,v);
   }
  }
  pick(0,req);
 }
 go((1<<12)-1);
 return {calls,hits,solution};
}

 return cases.map(L=>check(L,-1));
})();
if(regular.some(r=>r.hits)||regular.map(r=>r.calls).join()!=="557,283,211,229")throw Error("regular");
const six=(function(){
const P=[...Array(64).keys()].filter(i=>pop(i)===2), N=18, W=11;
function pop(m){let n=0;for(;m;m&=m-1)n++;return n;}
const z=m=>31-Math.clz32(m&-m);
function bits(m){let a=[];for(;m;m&=m-1)a.push(z(m));return a;}
function perm(a){return a.length<=1?[a]:a.flatMap(i=>perm(a.filter(j=>j!==i)).map(x=>[i,...x]));}
const QQ=perm([0,1,2,3,4,5]).map(p=>P.map(e=>P.indexOf(bits(e).reduce((v,k)=>v|1<<p[k],0))));
function check(L,target){
 const A=new Uint32Array(N),d=new Uint8Array(N),C=new Uint32Array(W);
 function edge(i,j){A[i]^=1<<j;A[j]^=1<<i;}
 for(let i=1;i<=6;i++)edge(0,i);
 for(let j=0;j<W;j++)for(let i=0;i<6;i++)if(L[j]>>i&1)edge(i+1,j+7);
 for(let i=0;i<N;i++){d[i]=pop(A[i]); if(i>0&&i<7&&(d[i]<4||d[i]>6))return {calls:0,hit:null};}
 for(let i=0;i<W;i++)for(let j=0;j<W;j++)if(i!==j&&!(L[i]&L[j]))C[i]|=1<<j;
 let calls=0,hit=null;
 function ok(i,j){
  if(d[i]>=6||d[j]>=6||A[i]&A[j])return false;
  for(let m=A[i];m;m&=m-1)if(pop(A[z(m)]&A[j])>=2)return false;
  for(let m=A[j];m;m&=m-1)if(pop(A[z(m)]&A[i])>=2)return false;
  return true;
 }
 function go(left,remaining){
  calls++;
  if(!remaining){for(let i=7;i<N;i++)if(d[i]<4)return;hit=Array.from(A);return;}
  if(!left)return;
  let i=-1,cand=0,score=Infinity,cap=0,total=0,sumMin=0;
  for(let m=left;m;m&=m-1){
   const u=z(m);let X=0;
   for(let q=C[u]&left;q;q&=q-1){const v=z(q);if(ok(u+7,v+7))X|=1<<v;}
   let k=pop(X), lo=Math.max(0,4-d[u+7]);sumMin+=lo;cap+=Math.min(k,6-d[u+7]);total+=k;
   if(k<lo)return;
   if(k-lo<score){score=k-lo;i=u;cand=X;}
  }
  if(2*remaining>cap||2*remaining>total||2*remaining<sumMin)return;
  const u=i+7, lo=Math.max(0,4-d[u]), hi=Math.min(pop(cand),6-d[u],remaining);
  left^=1<<i;
  function choose(C,h,count){
   if(hit)return;
   if(!h){go(left,remaining-count);return;}
   for(let m=C;pop(m)>=h;m&=m-1){
    let j=z(m),v=j+7;if(!ok(u,v))continue;
    edge(u,v);d[u]++;d[v]++;choose(m&(m-1),h-1,count);d[u]--;d[v]--;edge(u,v);
   }
  }
  for(let k=hi;k>=lo&&!hit;k--)choose(cand,k,k);
 }
 go((1<<W)-1,target);return {calls,hit};
}
const seen=new Uint8Array(1<<P.length),rows=[],config={8:[[3,0]],9:[[1,1],[2,0]],10:[[0,1],[1,0]],11:[[0,0]]};
for(let M=1;M<seen.length;M++){
 const k=pop(M);if(!config[k]||seen[M])continue;
 for(const f of QQ)seen[bits(M).reduce((a,i)=>a|1<<f[i],0)]=1;
 const L=bits(M).map(i=>P[i]); const valid=QQ.filter(f=>bits(M).reduce((a,i)=>a|1<<f[i],0)===M);
 for(const [s,o] of config[k]){
  if(k+s+o!==11)throw Error("counts");
  const tag=2*k+s; let count=0,calls=0,hit=null,labels;
  function add(R,lo){
   if(hit)return;
   if(R.length<s){for(let i=lo;i<6;i++)add([...R,i],i);return;}
   const y=R.join("");
   for(const f of valid){
    const im=R.map(i=>z(P[f[P.findIndex(p=>p===(1<<i|1<<((i+1)%6)))]]&P[f[P.findIndex(p=>p===(1<<i|1<<((i+2)%6)))]]));
    if(im.sort().join("")<y)return;
   }
   labels=L.concat(R.map(i=>1<<i),Array(o).fill(0));const r=check(labels,39-tag);count++;calls+=r.calls;hit=r.hit;
  }
  add([],0);rows.push({M,k,s,o,count,calls,hit,labels:hit?labels:undefined});
  if(hit)return {rows,hit,labels};
 }
}
const charts=rows.reduce((a,x)=>a+x.count,0),calls=rows.reduce((a,x)=>a+x.calls,0);
return {rows,hit:null,charts,calls};})();
if(six.hit||six.rows.length!==105||six.charts!==1105||six.calls!==1354769)throw Error("degree six");
const A=[62,35137,70273,9409,18177,30721,66058,18700,12434,41044,71704,132258,34084,131880,98480,152066,148548,108544];
function pc(m){let n=0;for(;m;m&=m-1)n++;return n;}
if(A.length!==18||A.reduce((a,b)=>a+pc(b),0)!==88)throw Error("order or size");
for(let i=0;i<18;i++){
 if(A[i]>>i&1)throw Error("loop");
 for(let j=0;j<i;j++){
  const a=A[i]>>j&1,b=A[j]>>i&1,c=pc(A[i]&A[j]);
  if(a!==b||(a&&c)||c>2)throw Error("invalid witness");
 }
}
console.log({regular:regular.map(x=>x.calls),sixCharts:six.charts,sixCalls:six.calls,witness:A});
```
