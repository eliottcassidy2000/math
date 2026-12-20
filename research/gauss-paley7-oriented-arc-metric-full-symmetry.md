# The oriented 240-word arc metric has exactly S7 times converse

Compare [the exact S8 symmetry of the unsigned 120-word face metric](https://github.com/eliottcassidy2000/math/blob/430c966540b81be0f4ff111f82aff4b2fb394e62/research/euclid-paley7-face-code-point-plane-geometry.md#the-eighth-label-realizes-the-full-group-on-the-35-face-coordinates) with ordinary Hamming distances on the 240 labelled arc words. The latter isometry group is **S7 × C2**, of order **10,080**. All its operations are actual physical relabellings with optional global converse, not extra symmetries of an abstract distance table. Its image on unsigned torus words is exactly the physical S7, an index-eight subgroup of the unsigned face metric's S8.

The lower bound follows from relabelling and global reversal. S7 acts faithfully: a permutation fixing every labelled word preserves every six-arc difference support, and in particular every disjoint triangle-pair support of the nearest case. These have one omitted vertex; every vertex can be that omitted label. Thus the permutation fixes every vertex. Converse commutes with relabelling, and cannot equal any relabelling across all words since the center of S7 is trivial.

For the upper bound, fix one word (physical relabellings are transitive). Refine each pair by its distance and the histogram of the two distances to all third words. Every distance isometry preserves this code; preserving the code in turn preserves raw distance because that is part of the code. Extending a labelled partial bijection using the pair codes leaves exactly 42 complete stabilizer maps (9704 search nodes). Because the action is transitive on 240 points, this makes the upper bound 240×42. In the unsigned metric the converse kernel disappears, but seven transformations that change the distinguished eighth label become available; together those complement the physical subgroup by a factor of eight. No claim is made about arbitrary tournament metrics.

```js
const W=(()=>{
const P=[1,2,4],E=[],Q=[];for(let a=0;a<7;a++)for(let b=a+1;b<7;b++){let i=E.length;E.push([a,b]);Q[a*7+b]=i;Q[b*7+a]=i;}
const old=E.reduce((m,[a,b],i)=>m|(P.includes(b-a)?1<<i:0),0);
const F=[];for(let a=0;a<7;a++)for(let b=a+1;b<7;b++)for(let c=b+1;c<7;c++)F.push([a,b,c]);
const arcs=(t,a,b)=>((t>>Q[a*7+b]&1)===(a<b?1:0));
function read(bits){
 let f=[],d=new Uint8Array(21),V=Array.from({length:7},()=>[]);
 for(let [a,b,c] of F)if(arcs(bits,a,b)===arcs(bits,b,c)&&arcs(bits,b,c)===arcs(bits,c,a)){
   f.push([a,b,c]);d[Q[7*a+b]]++;d[Q[7*a+c]]++;d[Q[7*b+c]]++;V[a].push([b,c]);V[b].push([a,c]);V[c].push([a,b]);
 }
 let regular=V.every((_,a)=>[0,1,2,3,4,5,6].filter(b=>b!==a&&arcs(bits,a,b)).length===3);
 const torus=d.every(x=>x===2)&&V.every(edges=>{
  const W=new Set(edges.flat()),todo=[edges[0][0]],seen=new Set(todo);
  for(let i=0;i<todo.length;i++)for(let edge of edges)if(edge.includes(todo[i]))for(let v of edge)if(!seen.has(v)){seen.add(v);todo.push(v);}
  return W.size===seen.size;
 });
 return {f,d:Array.from(d),regular,torus};
}

const incident=Array.from({length:7},(_,a)=>E.reduce((m,[u,v],i)=>m|((a===u||a===v)?1<<i:0),0));
const high=Array.from({length:7},(_,a)=>E.reduce((m,[u,v],i)=>m|(a===v?1<<i:0),0));
const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n};
let words=[];let regular=0,torus=0,distance={},sample={};
for(let w=0;w<(1<<21);w++){
 if(incident.some((m,j)=>pc(m&(w^high[j]))!==3))continue;
 regular++;
 if(read(w).torus){words.push(w);torus++;let d=pc(old^w);distance[d]=(distance[d]||0)+1;sample[d]??=E.filter((_,i)=>((old^w)>>i&1));}
}
return {E,words,old};})();
const audit=({words,old})=>{
const N=words.length,pc=x=>{let n=0;for(;x;x&=x-1)n++;return n;}, raw=words.map(x=>words.map(y=>pc(x^y)));
const sig=new Map(),C=[];
for(let i=0;i<N;i++){const a=new Int16Array(N);for(let j=0;j<N;j++){
 let h=new Uint8Array(484);for(let k=0;k<N;k++)h[raw[i][k]*22+raw[j][k]]++;
 let key=String(raw[i][j])+":"+String.fromCharCode(...h);
 if(!sig.has(key))sig.set(key,sig.size);
 a[j]=sig.get(key);
}C.push(a);}
const root=words.indexOf(old), pairs=[[root,root]], used=new Uint8Array(N), done=new Uint8Array(N);used[root]=done[root]=1;
let count=0,nodes=0,bestDepth=0;
function go(){
 nodes++;bestDepth=Math.max(bestDepth,pairs.length);if(pairs.length===N){count++;return;}
 let s=-1,Q=null;
 for(let i=0;i<N;i++)if(!done[i]){
  const opts=[];
  outer:for(let j=0;j<N;j++)if(!used[j]){
    for(let [a,b] of pairs)if(C[a][i]!==C[b][j]||C[i][a]!==C[j][b])continue outer;
    opts.push(j);
  }
  if(Q===null||opts.length<Q.length){s=i;Q=opts;if(Q.length<=1)break;}
 }
 done[s]=1;
 for(const j of Q){used[j]=1;pairs.push([s,j]);go();pairs.pop();used[j]=0;}
 done[s]=0;
}
go();return {types:sig.size,rootOrbit:N,stabilizer:count,order:N*count,nodes,bestDepth};};
if(JSON.stringify(audit(W))!=="{\"types\":14,\"rootOrbit\":240,\"stabilizer\":42,\"order\":10080,\"nodes\":9704,\"bestDepth\":240}")throw Error("oriented arc metric");
```
