# Two terminal clocks decode every capped Rule 30 prefix at size 128

Fix the right seed and let \(n\) be the number of unknown left bits read so far. In the delayed Rule 30 tournament, restrict to prefixes whose common chronological period is at most 128. Then **the final two chronological clock words, with their common time-zero phase and \(n\), recover the entire \(n\)-bit prefix**. In fact the minimal common period of those two words is already the period of the whole prefix. This is a marked statement about two time circles; it does not identify either vertex in the bare finite graph.

The new check is an incoming-edge calculation on the [128-phase quotient](https://github.com/eliottcassidy2000/math/blob/3e44b862aa8ecd1bdb6021bfb929773d307e0fc8/05-knowledge/results/nemenyi_rule30_delayed_end_clock_cap128_phase_quotient_20261211.md). It gives a labeled inverse and an exact loss from forgetting time phase, beyond [Fermat's independent fair-tape tail](https://github.com/eliottcassidy2000/math/commit/825daf7fcca6d06e69d3a76971cd7cc365da2db5).

## Literal indegree from the quotient

For an orbit \(v\), let \(d_v\) be its size, equivalently the common period of its two words. Keep both transitions if the two integration constants hit the same orbit. A single quotient transition \(u\to v\), as enumerated at a representative of \(u\), contributes \(d_u\) literal directed edges. Time translation makes the total incoming degree constant on all \(d_v\) targets. Hence the literal indegree at a phase of \(v\) is exactly \(\sum_{u\to v} d_u/d_v\).

The replay finds 1,121,549 transient orbits of literal indegree one, and one transient orbit of literal indegree two. The latter has two phases, and all four of its incoming edges are from live states. Those are the familiar equal-alternator exits, available both from the two first-bit stem states and from the two opposite-alternator states. The live portion has the original source, the two first-bit stems, and the two opposite-alternator states. The transient portion is acyclic by pruning and cannot return to live vertices. Thus once the two root phases are reached, they head two disjoint literal trees. This proves rather than assumes that no competing transient paths ever merge after the first exit.

To decode, if the terminal pair is transient, follow the unique literal predecessors back to its corresponding root phase. This fixes the entire suffix and its length. The known total \(n\) fixes the length of the preceding live prefix, and the requisite root phase chooses exactly one of the two alternating live paths at that length. If the terminal pair is live, its phase determines which of the two paths was taken (or the initial state when \(n=0\)). This proves injectivity at every length. By orbit-size reconstruction the numbers of literal pairs of period \(\le d\) in the cap-128 search are \(7,11,35,67,2115,171779,143381763\) for \(d=2,4,8,16,32,64,128\). They match the directly searched lower-cap graphs, which embed by repetition, hence every lower-period pair is reachable at its own cap. Its unique post-exit path and the matching live phase can then be read entirely at this lower cap at any length that reaches it. No earlier address of a capped prefix can have a period larger than the terminal pair's.

## Late conditional phase loss

At \(n\ge2034\) all 143,381,758 transient states are represented once, and the two never-exiting prefixes contribute one each. Thus the terminal pair is uniform on those \(143,381,760\) literal states under fair input conditioned on the cap. The counts by terminal pair period are
\[
\begin{array}{c|rrrrrrr}
d&2&4&8&16&32&64&128\\\hline
\#&4&4&24&32&2048&169664&143209984 .
\end{array}
\]
Forgetting time zero (retaining only the two-word orbit) loses exactly \(\log_2 d\) bits on an orbit of size \(d\). Nearly all surviving prefixes at these lengths are consequently in 128-way ambiguity classes when phase is erased. Marking the phase restores the complete labeled prefix, with no assumption about recovering the birth order from the graph. This is a different information loss from forgetting all marks and looking only at the A000568 classes.

## Replay

The standalone certificate computes 2,033 transient depth layers and the literal indegree and period histograms. It uses orbit multiplicity throughout rather than materializing 143 million pairs.

```js

function test(P,cap){
 const N=BigInt(P),M=(1n<<N)-1n;
 function rot(x,k){const b=BigInt(k);return (x<<b&M)|(x>>BigInt(P-k));}
 const code=(u,v)=>(u<<N)|v;
 function least(s){
  let i=0,j=1,k=0;
  while(i<P&&j<P&&k<P){
   let h=(i+k)%P,l=(j+k)%P;
   let a=s[h],b=s[l];
   if(a===b){k++;continue;}
   if(a>b){i+=k+1;if(i===j)i++;}else{j+=k+1;if(i===j)j++;}
   k=0;
  }
  return Math.min(i,j);
 }
 const cache=new Map();
 function meta(x){
  let a=cache.get(x);if(a)return a;
  const s=x.toString(2).padStart(P,'0');
  const h=least(s);
  let d=P;while(d>1&&rot(x,d/2)===x)d/=2;
  a=[h,d,rot(x,h)];cache.set(x,a);return a;
 }
 function norm(u,v){
  const [h,d,a]=meta(u);let b=rot(v,h),best=b;
  for(let j=d;j<P;j+=d){b=rot(b,d);if(b<best)best=b;}
  return code(a,best);
 }
 const nodes=[M],seen=new Map([[M,0]]),e0=[],e1=[],toParents=[],nextParents=[],head=[],remain=[];
 for(let i=0;i<nodes.length;i++){
  const v=nodes[i]&M,u=nodes[i]>>N;let b=u|v;
  for(let j=1;j<P;j*=2)b^=b<<BigInt(j);
  if(b>>BigInt(P-1)&1n){e0.push(-1);e1.push(-1);remain.push(0);continue;}
  b=(b<<1n)&M;
  const get=w=>{
   const k=norm(v,w);let f=seen.get(k);
   if(f===undefined){f=nodes.length;nodes.push(k);seen.set(k,f);}
   toParents.push(i);nextParents.push(head[f]??-1);head[f]=toParents.length-1;
   return f;
  };
  e0.push(get(b));e1.push(get(b^M));remain.push(2);
  if(nodes.length>cap)return {P,total:nodes.length,cap:true};
 }
 let dead=[],rank=new Int32Array(nodes.length).fill(1);
 for(let j=0;j<nodes.length;j++)if(!remain[j])dead.push(j);
 for(let i=0;i<dead.length;i++)for(let h=head[dead[i]]??-1;h>=0;h=nextParents[h]){
  const k=toParents[h];rank[k]=Math.max(rank[k],1+rank[dead[i]]);
  if(--remain[k]===0)dead.push(k);
 }
 let live=0,first4=0,named=0,bad=0,entry=-1;
 const ds=Int16Array.from(nodes,x=>Math.max(meta(x>>N)[1],meta(x&M)[1]));
 const count={};let merges=0,deadNamed=0,fromLive=0;let ROOT=-1;
 for(let i=0;i<nodes.length;i++)if(!remain[i]){
  let src=0;for(let h=head[i]??-1;h>=0;h=nextParents[h]){
   const j=toParents[h];src+=ds[j];
   if(remain[j]){fromLive+=ds[j];if(ROOT>=0&&ROOT!==i)throw Error('second root orbit');ROOT=i;}
  }
  if(src%ds[i])throw Error("orbit incoming");
  const a=src/ds[i];count[a]=(count[a]??0)+1;
  if(a!==1)merges+=ds[i];deadNamed+=ds[i];
 }
 for(let i=0;i<nodes.length;i++){
  const x=nodes[i],u=x>>N,v=x&M;
  const d=Math.max(meta(u)[1],meta(v)[1]);
  named+=d;
  if(remain[i]){live++;if(d>2)bad++;}
  if(d<=2)for(const j of [e0[i],e1[i]])if(j>=0&&!remain[j]&&rank[j]>first4&&Math.max(meta(nodes[j]>>N)[1],meta(nodes[j]&M)[1])===4){
   first4=rank[j];entry=i;
  }
 }
 
 let headWord="",walkWord="";
 if(entry>=0){
  function actual(u,v){
   let b=u|v;for(let j=1;j<P;j*=2)b^=b<<BigInt(j);
   if(b>>BigInt(P-1)&1n)return [];
   b=(b<<1n)&M;return [b,b^M];
  }
  const todo=[[0n,M,"1"]],have=new Set([M]);let hit=null;
  for(let i=0;i<todo.length&&!hit;i++){
   const [u,v,w]=todo[i];for(const x of actual(u,v)){
    const p=code(v,x), f=seen.get(norm(v,x));
    const d=Math.max(meta(v)[1],meta(x)[1]);
    if(d===4&&!remain[f]&&rank[f]===first4){headWord=w;hit=[v,x,f];break;}
    if(d<=2&&!have.has(p)){have.add(p);todo.push([v,x,w+String(x&1n)]);}
   }
  }
  if(!hit)throw Error("no literal maximizer");
  while(hit){
   const [u,v,f]=hit;walkWord+=String(v&1n);hit=null;
   for(const x of actual(u,v)){const j=seen.get(norm(v,x));if(!remain[j]&&rank[j]===rank[f]-1){hit=[v,x,j];break;}}
  }
  if(walkWord.length!==first4)throw Error("bad literal maximizer");
 }
 
 const depth=new Int32Array(nodes.length).fill(-1),Q=[ROOT],layers=[],periodCounts={};depth[ROOT]=0;
 for(let t=0;t<Q.length;t++){
  const v=Q[t],j=depth[v];
  layers[j]=(layers[j]??0)+ds[v];periodCounts[ds[v]]=(periodCounts[ds[v]]??0)+ds[v];
  for(const x of [e0[v],e1[v]])if(x>=0){
   if(remain[x])throw Error('return to live');
   if(depth[x]<0){depth[x]=j+1;Q.push(x);}
   else if(depth[x]!==j+1)throw Error('multiple depths');
  }
 }
 if(Q.length!==nodes.length-live||layers.length!==1+first4||layers.reduce((a,b)=>a+b)!==deadNamed)throw Error('depth');
 return {P,total:nodes.length,live,first4,named,bad,count,merges,deadNamed,fromLive,depths:layers.length,first:layers.slice(0,10),last:layers.slice(-10),periodCounts};
 
}
const r=test(128,3000000);
const check=(a,m)=>{if(!a)throw Error(m)};
check(!r.cap&&r.total===1121553&&r.bad===0&&r.live===3,"graph");
check(r.count[1]===1121549&&r.count[2]===1&&r.merges===2&&r.fromLive===4,"indegrees");
check(r.deadNamed===143381758&&r.depths===2033,"weights");
check([2,4,8,16,32,64,128].map(p=>r.periodCounts[p]).join()==="2,4,24,32,2048,169664,143209984","periods");
console.log(r);

```
