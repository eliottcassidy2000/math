# The exact price of using just one simultaneous pair in the gap-20 bridge

Keep the six base words, the 198-site floor, the endpoint depth cap, and the 89# wheel enlarged by {103,127}. Start and finish at peaks in opposite components. Count one physical step for a swap, insertion or deletion, and one change for each prime dial that moves. A double means two dials move in the same action. No change without a physical step is allowed.

The [physical geodesic and whole-address replay](https://github.com/eliottcassidy2000/math/blob/2ee14a0ebacbcdc9e7641e0e57a4a214013656d3/05-knowledge/results/gilbreath_gap20_all_peak_geodesic_crt_transport_cost_20261212.md) and [unique-pivot metric](https://github.com/eliottcassidy2000/math/commit/0f328c10c276f404ce24da3a6fa1ca41419e74d8) give the comparisons for unbounded width and width at most two. Here is the sharper trade: **if just one double is allowed in the entire route, every pair needs exactly two more physical actions than its width-two geodesic.** The extra actions trade away one simultaneous change but raise total dial changes by one. This is not a statement about replacing the one required double by singles.

| Pairs | Shortest width-two steps | Cheapest total on that route | Shortest with just one double | Total with just one double |
|---|---:|---:|---:|---:|
| 4 | 6 | 8 | 8 | 9 |
| 38 | 7 | 9 | 9 | 10 |
| 88 | 8 | 10 | 10 | 11 |

These are the complete two-objective frontiers for steps versus number of doubles at width two: zero doubles cannot connect the phases, every pair has a shortest width-two route with just two doubles, and larger counts of doubles are dominated. Equivalently, **no minimum-total width-two route is longer than a width-two geodesic**. A route one step longer still needs two doubles, and if it uses just one then its length is at least two steps longer.

There is also an unrestricted implication. Any path with a triple or wider move costs at least two dial changes in excess of its physical length. A width-two path cannot use total fewer than its optimal physical length plus two, as just shown. Therefore the Shannon geodesic total, unrestricted-width physical distance plus two, is a global lower bound for all coherent physical paths and is attained. In this instance optimizing total dial changes first never produces a longer route than optimizing physical length first.

## Why the computation is complete

Enumerate every address whose exact omission mask has at most ten sites and whose binary depth is at most 16. The projection masks are formed by unions, taking one residue class per prime. Empty classes share a representative at that prime; separately replacing all empty classes by that representative preserves every physical board and cannot increase edge width, total changes, or the number of doubles. The retained lifts are therefore enough for either optimum. The enumeration gives 168,382 vertices at the global depth cap. Only 11 residue coordinates vary. Mixed-radix hashing on all but one or two dials detects **all** possible widths one and two; reject a pair if the physical omission masks are not joined by a legal step. This yields 1,833,993 single edges and 12,674,840 double edges before restricting to individual endpoint caps.

The projections to residue 61 separate the two peak components. Exactly one edge in this reduced lift changes that dial, the double 61/127. Any one-double route must take that edge once and can only use singles on each arm. Two ordinary breadth-first searches rooted at its ends, using only single edges within the endpoint cap, thus give the exact one-double optimum, not just an example. To compare against general width-two paths, search once more with both widths, first in physical steps then additive dial cost; a second set of weighted searches prices dial changes directly. All searches allow nonmonotone paths, with no Boolean-face restriction. The observed distance-plus-two minimum also follows from the one-double distances and ordinary width-two geodesics.

The replay takes the literal `SRC` string from the first linked note. Keep that line and then run the following. As an extra control it checks the physical length after forbidding the nonpivot pair 83/103 (column five inside the recorded summary, not a claim about the price of that ban).

```js
const BANK=Function(SRC.slice(0,SRC.indexOf("function calc(A,B)"))+`let board=[[0n]];for(const A of bins){
 const C=[...new Set(A.filter(v=>packed.every(s=>!(s&v))))];
 if(C.length===1&&C[0]===0n)continue;
 const S=new Set;for(const [m]of board)for(const v of C){const x=m|v;if(pop(x)<=10)S.add(x);}
 board=[...S].map(v=>[v]);}

const Hmax=Math.max(...peaks.map(entry)), eligible=board.map(([m])=>[m,entry(m)]).filter(([_,h])=>h<=Hmax), hh=Object.assign({},...Array.from(new Set(eligible.map(x=>x[1]))).map(h=>({[h]:eligible.filter(x=>x[1]===h).length})));
const ad=eligible.map(([m,h])=>[String(m),h,addresses(m)]);
return {Hmax,hh,ad,Ps,peaks:peaks.map(String),group};`)();
function graph(D,B){
 const masks=D.ad.map(x=>BigInt(x[0])), bidx=new Map(masks.map((x,i)=>[x,i])), H=D.ad.map(x=>x[1]);
 const count=m=>{let n=0;for(;m;m&=m-1n)n++;return n;}, sizes=masks.map(count);
 const cols=B.Ps.map((_,i)=>[...new Set(D.ad.flatMap(([,,a])=>a.map(r=>r[i])))])
 .map((a,i)=>[a,i]).filter(([a])=>a.length>1);
 let q=1;const rad=cols.map(([a])=>{let z=q;q*=a.length;return z;});if(q>=2**53)throw Error("radix");
 const cmap=cols.map(([a,i])=>[new Map(a.map((x,i)=>[x,i])),i]), digs=cols.map(()=>[]), num=[],bd=[],ids=[],edges=[];
 D.ad.forEach(([,h,ls],i)=>{const a=[];for(const v of ls){let x=0;cmap.forEach(([m,j],k)=>{let n=m.get(v[j]);digs[k].push(n);x+=rad[k]*n});a.push(num.length);num.push(x);bd.push(i);edges.push([]);}ids.push(a);});
 const M=digs.map((a,k)=>Float64Array.from(a,x=>x*rad[k])), L=digs.length;
 let E=[0,0,0],port={},gate=null, skip=[];
 const p61=cols.findIndex(([_,i])=>B.Ps[i]===61),p83=cols.findIndex(([_,i])=>B.Ps[i]===83),p103=cols.findIndex(([_,i])=>B.Ps[i]===103);
 function pack(a,b){
  const one=b<0,m1=M[a],m2=one?null:M[b],d1=digs[a],d2=one?null:digs[b];
  const last=new Map(),prev=new Int32Array(num.length);
  for(let i=0;i<num.length;i++){
   const key=num[i]-m1[i]-(one?0:m2[i]);
   const j0=last.get(key)??-1;last.set(key,i);prev[i]=j0;
   for(let j=j0;j>=0;j=prev[j]){
    if(!one&&(d1[i]===d1[j]||d2[i]===d2[j]))continue;
    const bi=bd[i],bj=bd[j];if(bi===bj)continue;
    let u=masks[bi]^masks[bj],v=u&(u-1n);
    if(v&&(sizes[bi]!==sizes[bj]||(v&(v-1n))!==0n))continue;
    const w=one?1:2;const ban=a===Math.max(p83,p103)&&b===Math.min(p83,p103);const w0=ban?3:w;edges[i].push(4*j+w0);edges[j].push(4*i+w0);E[w]++;
    if(a===p61||b===p61){const x=digs[p61][i],y=digs[p61][j],k=[cols[p61][0][x],cols[p61][0][y]].sort().join("/");port[k]=(port[k]||0)+1;gate=[i,j].sort((u,v)=>digs[p61][u]-digs[p61][v]);}
   }
  }
 }
 for(let a=0;a<L;a++){pack(a,-1);for(let b=0;b<a;b++)pack(a,b);}
 const comps={},pm=B.peaks.map(x=>bidx.get(BigInt(x)));for(const [i,c]of B.group.entries())(comps[c]??=[]).push(pm[i]);
 const [A,T]=Object.values(comps).sort((a,b)=>a.length-b.length);
 function run(width){
 const out=[];
 for(const a of A)for(const cap of [...new Set(T.map(t=>Math.max(H[a],H[t])))]){
  const dist=new Int16Array(num.length).fill(-1),cost=new Int16Array(num.length),parent=new Int32Array(num.length).fill(-1),fifo=ids[a].slice();
  for(const i of fifo)dist[i]=0;
  for(let k=0;k<fifo.length;k++){const i=fifo[k],d=dist[i]+1;
   for(const z of edges[i]){const s=z%4,w=Math.min(s,2);if(w>width)continue;const j=(z-s)/4;
    if(H[bd[j]]>cap)continue;const c=cost[i]+w;
    if(dist[j]<0){dist[j]=d;cost[j]=c;parent[j]=i;fifo.push(j);}else if(dist[j]===d&&c<cost[j]){cost[j]=c;parent[j]=i;}
   }
  }
  for(const t of T)if(cap===Math.max(H[a],H[t])){
   let best=-1;for(const i of ids[t])if(dist[i]>=0&&(best<0||dist[i]<dist[best]||dist[i]===dist[best]&&cost[i]<cost[best]))best=i;
   let path=[];for(let i=best;i>=0;i=parent[i])path.push([String(masks[bd[i]]),D.ad[bd[i]][2][ids[bd[i]].indexOf(i)]]);
   out.push({a,t,cap,d0:count(masks[a]^masks[t])/2+2,dist:best<0?-1:dist[best],cost:best<0?-1:cost[best],reached:fifo.length,path:path.reverse()});
  }
 }
 return out;
 }
 
function weighted(start,cap,rule){
 const d=new Int32Array(num.length).fill(1000000),bucket=[[start]];d[start]=0;
 for(let n=0;n<bucket.length;n++){const q=bucket[n];if(!q)continue;
  for(const i of q)if(d[i]===n)for(const z of edges[i]){
   const s=z%4,w=Math.min(s,2),j=(z-s)/4;
   if(H[bd[j]]>cap||rule===1&&w!==1||rule===2&&s===3)continue;
   const k=rule===0?n+w:n+1;
   if(k<d[j]){d[j]=k;(bucket[k]??=[]).push(j);}
  }
 }
 return d;
}
const T0=run(2), summary={};
for(const cap of [13,15,16]){
 const dist=[0,1,2].map(rule=>gate.map(g=>weighted(g,cap,rule)));
 for(const o of T0.filter(x=>x.cap===cap)){
  const costs=dist.map((d,rule)=>{let a=Math.min(...ids[o.a].map(i=>d[1][i])),b=Math.min(...ids[o.t].map(i=>d[0][i]));return a+b+(rule===0?2:1);});
  const k=[o.dist,o.cost,...costs].join(",");
  summary[k]=(summary[k]||0)+1;
 }
}
return {n:num.length,E,port,gate:gate.map(i=>D.ad[bd[i]][2][ids[bd[i]].indexOf(i)]),T0,summary};
}
const result=graph(BANK,BANK);
const expect={"8,10,10,10,8":88,"7,9,9,9,7":38,"6,8,8,8,6":4};
if(result.n!==168382||JSON.stringify(result.E)!=="[0,1833993,12674840]"||JSON.stringify(result.port)!=='{"18/39":1}')throw Error("graph");
for(const k of Object.keys(expect))if(result.summary[k]!==expect[k])throw Error(JSON.stringify(result.summary));
if(Object.keys(result.summary).length!==3)throw Error("unclassified");
console.log(result.summary);
```
