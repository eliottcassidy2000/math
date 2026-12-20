# Five arc errors double adaptive Paley recovery, but leave all optimal fixed banks unchanged

Extend [Erdős's three-error Paley torus recovery](https://github.com/eliottcassidy2000/math/blob/29d07864864506825af417537f8fd88393db75c6/research/erdos-paley7-radius-three-marked-arc-banks.md). The number of changed arcs is known exactly, the corrupted labelled board is supplied, and a read asks for an original direction on one named arc.

At four flips, the counts of corrupted boards with 1,2,3,4 possible originals, conditioning on a fixed original, are 2079,1848,1722,336. Two adaptive trusted reads are necessary and sufficient. At five flips, 63 corrupted boards have nine candidate originals; no board has more. Exactly four adaptive trusted reads are necessary and sufficient in the worst case. The standalone census of adaptive-optimal depths 0 through 4 is 1533,2814,10290,5649,63 at five flips.

Yet at both radii universal fixed banks still need exactly 9 clean reads, 10 with one erasure, and 14 with one lie, with 945,42,105 optimal banks respectively. Two originals can be consistent with the same corrupt board at exact radius r if and only if their mutual distance is even and at most 2r: split the differing positions evenly between the two errors and choose any additional flips outside their difference. At radius four only the 490 supports of size six matter. At radius five there are an additional 1260 supports of size ten. **Every ten-support contains exactly two of the six-supports, and these overlap in four positions**. Thus the extra ambiguity can make a decision tree deeper but adds no independent fixed-bank constraint, at any required hit multiplicity. The proof checks distances and support containment on the labelled orbit, and fixed-bank search is a Boolean zeta transform on the unread coordinates.

```js
const boards=(()=>{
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
const adaptive=({E,words,old},r)=>{
let A=[];
function choose(i,k,m){if(!k){A.push(m);return;}for(let j=i;j<=21-k;j++)choose(j+1,k-1,m|(1<<j));}
choose(0,r,0);
const N=1<<21, C=new Uint8Array(N);for(let w of words)for(let e of A)C[w^e]++;
let hist={},max=0,maxWord=-1;for(let e of A){let b=old^e,k=C[b];hist[k]=(hist[k]||0)+1;if(k>max){max=k;maxWord=b;}}
const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n},levels={}, examples={};
for(let e of A){let b=old^e,V=words.filter(w=>pc(w^b)===r);const memo=new Map;
function depth(S){if(S.length<=1)return 0;let id=S.join();if(memo.has(id))return memo.get(id);let u=99;for(let i=0;i<21;i++){let L=S.filter(x=>x>>i&1),R=S.filter(x=>!(x>>i&1));if(!L.length||!R.length)continue;u=Math.min(u,1+Math.max(depth(L),depth(R)));}memo.set(id,u);return u;}
let y=depth(V);levels[y]=(levels[y]||0)+1;examples[y]??={bad:E.filter((_,i)=>e>>i&1),number:V.length};}
return {r,hist,levels,examples};}, fixed=({words},R,need)=>{
const N=1<<21,all=N-1,pc=new Uint8Array(N);for(let x=1;x<N;x++)pc[x]=1+pc[x&(x-1)];
const D=new Set();for(let i=0;i<words.length;i++)for(let j=0;j<i;j++){let d=words[i]^words[j];if(pc[d]<=2*R&&pc[d]%2===0)D.add(d);}
let bad=new Uint8Array(N);
for(let d of D){
 if(need===1)bad[d]=1;
 if(need===2)for(let u=d;u;u&=u-1)bad[d^(u&-u)]=1;
 if(need===3)for(let u=d;u;u&=u-1){let a=u&-u;for(let v=u^a;v;v&=v-1)bad[d^a^(v&-v)]=1;}
}
for(let b=1;b<N;b*=2)for(let j=0;j<N;j+=2*b)for(let i=j;i<j+b;i++)bad[i+b]|=bad[i];
let min=99,num=0,examples=[];
for(let un=0;un<N;un++)if(!bad[un]){
 let cost=21-pc[un];if(cost<min){min=cost;num=0;examples=[];}if(cost===min){num++;if(examples.length<1)examples.push(all^un);}
}
return {R,need,min,num,examples,diff:D.size};
};
const A=[adaptive(boards,4),adaptive(boards,5)];
if(JSON.stringify(A)!=="[{\"r\":4,\"hist\":{\"1\":2079,\"2\":1848,\"3\":1722,\"4\":336},\"levels\":{\"0\":2079,\"1\":1848,\"2\":2058},\"examples\":{\"0\":{\"bad\":[[0,1],[0,2],[0,3],[0,4]],\"number\":1},\"1\":{\"bad\":[[0,1],[0,2],[0,3],[1,2]],\"number\":2},\"2\":{\"bad\":[[0,1],[0,2],[0,3],[2,4]],\"number\":4}}},{\"r\":5,\"hist\":{\"1\":1533,\"2\":2814,\"3\":5082,\"4\":5208,\"5\":3171,\"6\":2142,\"7\":168,\"8\":168,\"9\":63},\"levels\":{\"0\":1533,\"1\":2814,\"2\":10290,\"3\":5649,\"4\":63},\"examples\":{\"0\":{\"bad\":[[0,1],[0,2],[0,3],[0,4],[0,5]],\"number\":1},\"1\":{\"bad\":[[0,1],[0,2],[0,3],[0,4],[1,5]],\"number\":2},\"2\":{\"bad\":[[0,1],[0,2],[0,3],[0,4],[1,2]],\"number\":3},\"3\":{\"bad\":[[0,1],[0,2],[0,3],[0,5],[1,5]],\"number\":5},\"4\":{\"bad\":[[0,1],[0,2],[0,3],[1,5],[2,4]],\"number\":9}}}]")throw Error("adaptive");
const Q=[4,5].flatMap(r=>[1,2,3].map(n=>fixed(boards,r,n)));
if(JSON.stringify(Q)!=="[{\"R\":4,\"need\":1,\"min\":9,\"num\":945,\"examples\":[2093056],\"diff\":490},{\"R\":4,\"need\":2,\"min\":10,\"num\":42,\"examples\":[2095104],\"diff\":490},{\"R\":4,\"need\":3,\"min\":14,\"num\":105,\"examples\":[2097024],\"diff\":490},{\"R\":5,\"need\":1,\"min\":9,\"num\":945,\"examples\":[2093056],\"diff\":1750},{\"R\":5,\"need\":2,\"min\":10,\"num\":42,\"examples\":[2095104],\"diff\":1750},{\"R\":5,\"need\":3,\"min\":14,\"num\":105,\"examples\":[2097024],\"diff\":1750}]")throw Error("fixed");
const S=new Set(),T=new Set();
const pc=x=>{let y=0;for(;x;x&=x-1)y++;return y;};
for(let i=0;i<boards.words.length;i++)for(let j=0;j<i;j++){let w=boards.words[i]^boards.words[j],d=pc(w);if(d===6)S.add(w);if(d===10)T.add(w);}
if(S.size!==490||T.size!==1260)throw Error("support counts");
for(let a of T){const W=[...S].filter(b=>(a&b)===b);if(W.length!==2||pc(W[0]&W[1])!==4)throw Error("support inclusion");}
```
