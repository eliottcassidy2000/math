# Exact fault tolerance of stop-count reads on the 81 maximal quartic settings

Continue [Shannon’s two-count decoder](https://github.com/eliottcassidy2000/math/blob/13494f96cfa567ef765d3bf14afbd2e7c4b80eda/research/gilbreath-quartic-alias-two-count-palette-decoder.md). The input is one of the 81 legal maximal markings, not an arbitrary illegal palette. A query returns the stop count over one full 15,015-step lap at the chosen intercept. Modulo 7 the polynomial permutes the index, so for counts (not chronology) 2,145 phase representatives suffice.

* **Two counts tolerate independent additive error ±3 on both reads**, e.g. at intercepts 75 and 780. The optimal minimum `L∞` separation is exactly **7**. No two-read strategy, even with feedback, handles error ±4 on each read.
* **One wholly wrong count costs exactly four reads**, even with feedback. Intercepts 0,3,6,15 are a fixed optimum. Any two of the four counts are injective: the word code therefore has Hamming distance at least three.

This counts numeric stop observations, unlike [Gauss’s Boolean full-fingerprint diagnosis](https://github.com/eliottcassidy2000/math/blob/f5e41e6b1b58e598fca0bbf2ac7d0543192c044b/research/gilbreath-quartic-full-intercept-quotient-sharp-noisy-diagnosis.md). It neither identifies exact alias digits nor reads actual primes.

## Optimality method

Subtract a query's value on the empty request mask. This translates the answers by a known constant and preserves every read property, making 1545 distinct normalized count rows. For separation d, form the set of unordered markings whose count difference at a row is strictly less than d. Two rows have `L∞` distance at least d iff their two sets of unresolved unordered pairs are disjoint. The finite search finds two normalized pairs at d=7 and none at d=8 (therefore none at d=9, the threshold for ±4).

For the adaptive lower bound at ±4, fix the first row. For each possible reported integer y, keep every marking whose first count lies in [y−4,y+4]. A second query can answer universally on that candidate set iff all its counts have pairwise difference at least 9. The replay excludes at least one first report for **every** first row, even allowing the second phase to vary independently with the report.

For the one-wholly-wrong-count lower bound, any first phase has a true count shared by two distinct markings. Give this common count. For any choice of the second phase, reply with its true value for the first marking. The first marking has not spent its error and the second has spent at most one. A third response equal to what the second marking would truthfully answer is consistent with both. This adversary works regardless of the choice of the third query. The four-read clique certificate attains the lower bound.

## Replay

```js
const read = ()=>{
const replay=()=>{
const D=[0,2,6,8,30,32,36,38],N=[60,62,66,68,-30,-28,-24,-22],P=[3,5,7,11,13],Q=15015;
const norm=x=>((x%Q)+Q)%Q;
const shifts=[];
for(let s=0;s<Q;s++){
 if(!D.every(d=>P.some(p=>(s+d)%p===0)))continue;
 const A=D.reduce((m,d,i)=>m|(P.slice(0,4).some(p=>(s+d)%p===0)?1<<i:0),0);
 const B=N.reduce((m,d,i)=>m|(P.some(p=>(s+d)%p===0)?1<<i:0),0);
 shifts.push([s,A,B]);
}
const f=Array.from({length:Q},(_,j)=>norm(norm(j*j)**2+3*j));
const counts=Array.from({length:9},()=>new Uint16Array(Q));
for(let i=0;i<9;i++){
 let e=i?1<<(i-1):0;
 const C=counts[i], A=shifts.filter(([s,a,b])=>(a&(255^e))===(255^e)&&(b&e)===e);
 for(const [s] of A)for(const t of f)C[norm(s-t)]++;
}
const E=Array.from({length:256},(_,e)=>e).filter(e=>!((e>>4)&e&15));
const read=b=>E.map(e=>counts[0][b]+counts.slice(1).reduce((v,c,i)=>v+((e>>i)&1)*(c[b]-counts[0][b]),0));
const max=Math.max(...Array.from({length:2145},(_,b)=>new Set(read(b)).size));
const A=read(0),B=read(3);
if(max!==76||new Set(A.map((x,i)=>x+513*B[i])).size!==81)throw Error("decoder");
return Array.from({length:2145},(_,b)=>read(b));
};
return replay();};
const scan = R=>{
 const J=[];for(let i=0;i<81;i++)for(let j=0;j<i;j++)J.push([i,j]);
 const sig=R.map(row=>row.map(x=>x-row[0]).join()), chosen=[];
 const S=new Set();for(let i=0;i<R.length;i++)if(!S.has(sig[i])){S.add(sig[i]);chosen.push(i);}
 const collision=(b,d)=>{const x=new Uint32Array(102); for(let k=0;k<J.length;k++){let [i,j]=J[k];if(Math.abs(R[b][i]-R[b][j])<d)x[k>>>5]|=1<<(k&31);}return x;};
 let stats=[],graph=[];
 for(let d=1;d<=12;d++){
 const B=chosen.map(b=>collision(b,d)), N=chosen.length;
 const adj=Array.from({length:N},()=>new Set());
 let pairs=0,first=null;
 for(let i=0;i<N;i++)for(let j=i+1;j<N;j++){
 if(B[i].every((x,k)=>(x&B[j][k])===0)){pairs++;if(!first)first=[chosen[i],chosen[j]];adj[i].add(j);}
 }
 if(d===1)graph=adj;
 stats.push([d,pairs,first]);if(!pairs)break;
 }
 let clique=null;
 outer: for(let i=0;i<chosen.length;i++)for(const j of graph[i])for(const k of graph[j])
 if(graph[i].has(k))for(const m of graph[k])if(graph[i].has(m)&&graph[j].has(m)){clique=[i,j,k,m].map(x=>chosen[x]);break outer;}
 return {n:chosen.length,stats,clique};
};

const q=
R=>{
 const seen=new Set(),rows=[];
 for(let i=0;i<R.length;i++){const r=R[i].map(x=>x-R[i][0]);let k=r.join();if(!seen.has(k)){rows.push([i,r]);seen.add(k);}}
 function works(i,e){
  const C=new Map(),[b0,A]=rows[i];
  for(let j=0;j<A.length;j++)for(let y=A[j]-e;y<=A[j]+e;y++)(C.get(y)??(C.set(y,[]),C.get(y))).push(j);
  const U=[...new Map([...C.values()].filter(L=>L.length>1).map(a=>[a.join(),a])).values()].sort((a,b)=>b.length-a.length);
  const which=[];
  for(const ids of U){
   let j=rows.findIndex(([b,B],k)=>k!==i&&ids.every((x,i)=>ids.slice(0,i).every(y=>Math.abs(B[x]-B[y])>2*e)));
   if(j<0)return false;which.push(rows[j][0]);
  }
  return [b0,U.length,new Set(which).size];
 }
 const A=[];for(let e=4;e<=20;e++){
  let q=null;for(let i=0;i<rows.length;i++)if(q=works(i,e))break;
  A.push([e,q]);if(!q)break;
 }
 return A;
};
const R=read(), first=scan(R), second=q(R);
if(JSON.stringify(first)!=="{\"n\":1545,\"stats\":[[1,248439,[0,3]],[2,95766,[0,5]],[3,9052,[0,128]],[4,3504,[0,128]],[5,147,[75,128]],[6,124,[75,128]],[7,2,[75,780]],[8,0,null]],\"clique\":[0,3,6,15]}"||
 JSON.stringify(second)!=='[[4,false]]')throw Error("count-noise census");
```
