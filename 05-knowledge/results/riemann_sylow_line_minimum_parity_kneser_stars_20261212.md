# The shortest Sylow parity witness is an odd graph on 35 lines

On the [Sylow–line incidence](https://github.com/eliottcassidy2000/math/commit/8b7c4a4245857db06ef0b75b314e2a7bc6c83397), take a nonempty binary set of lines meeting every Sylow point evenly. Its minimum size is **35**, and there are exactly **150** minimum witnesses. Contracting each touched point to the edge between its two selected lines gives the odd graph **KG(7,3)** on every minimum witness. In the physical Hoffman–Singleton action, the witnesses split as **50 vertex stars and 100 coclique complements**. This minimum is global, not restricted to translation-invariant sets. It is a line-side result; it does not assert the same minimum on the transpose.

## The lower bound and the exact count

The [common-line relation](https://github.com/eliottcassidy2000/math/commit/596423a19aa2173613fc3a1d122cea9a4b8d702d) constructs the incidence from the repair graph. About a line root the bipartite distance layers 0 to 6 have sizes 1,4,12,36,108,324,594. Every site through layer 5 has a unique shortest path from the root, and a line in layer 6 has at most two. The replay checks this rooted claim and transitivity of the five physical automorphisms on all 1750 lines.

Root at any selected line. The four intervening points need at least one further selected line each, giving at least four selected lines in layer 2. Each selected layer-2 line then forces at least three selected lines in layer 4, with no repetitions because of the rooted tree. In turn the layer-4 lines have at least 36 distinct outward points. Each must meet another selected line, necessarily in layer 6. Such a line serves at most two of these points, so at least 18 more lines are necessary. In all this gives 1+4+12+18=35. At equality no selected lines can lie beyond layer 6.

Shorten the binary incidence kernel to the 715 lines within this radius. Exact binary elimination gives dimension three, with eight word weights
```
0, 35, 35, 35, 68, 68, 68, 103 .
```
All three words of weight 35 contain the root, and their contracted graphs are checked against the disjointness graph on 3-subsets of seven items. By transitivity there are exactly three minimum witnesses through each line. Double count incidences to get 1750·3/35=150. Two distinct minimum witnesses meet in at most one line: if they meet, work at a shared root, where the sum of any two distinct weight-35 words has weight 68.

## The original 50 vertices are still there

The physical permutations produce orbits of sizes 50 and 100 on the minimum witnesses. The 50 form a partition of the 1750 lines. There is a unique equivariant matching between this partition and the original physical vertices. In the block of vertex v, the 35 lines are canonically the triples T⊂N(v), with adjacency of their contracted carrier exactly disjointness. The replay constructs this matching by the physical vertex stabilizer action on the seven neighbors; this is stronger than comparing the abstract graphs or their spectra.

For a Sylow point whose original retained edge is {v,w}, its four incident lines lie two each in the blocks of v and w. On the v side the two incident triples are disjoint and omit w between them, and likewise on the w side. Equivalently, the four points on a line (v,T) have retained edges {v,u} for exactly the four neighbors u∉T. These checks recover the actual retained-edge labels, not just a size-175 quotient.

Each of the other 100 witnesses hits 35 distinct vertex blocks. The complementary 15 vertices form an original Hoffman–Singleton coclique, and every original size-15 coclique occurs exactly once. More precisely a coclique S gives the lines
```
              (v, N(v) ∩ S),  one for each v outside S.
```
The replay verifies this canonical identification and enumerates the cocliques independently by clique search in the complement.

The 100 coclique witnesses also form a double cover of the line set. Joining two cocliques when their witnesses share a line gives a connected 35-regular bipartite graph with sides of size 50. Consequently the minimum words split into **three partitions of the line set**, each with 50 disjoint copies of KG(7,3): the physical-vertex partition and the two sides of the coclique overlap graph. This statement concerns these 50-block partitions, rather than the earlier 175-object charts.

## Archive connections

- [The Kneser substrate of tournament edge pairs](https://github.com/eliottcassidy2000/math/commit/1d25fa4459643bcb865c815168f3faa1d1865867) uses the disjointness graph on 2-subsets. Here the finite carrier is the next odd Kneser graph on neighbor triples, with its actual physical-edge complement mark.
- [Binary readers at positive error radii](https://github.com/eliottcassidy2000/math/commit/8a60e2ed415abb256fd14b432783429527e7ce27) distinguish missing a read from changing the underlying code. Here shortening to a geometrically prescribed ball gives an exact three-dimensional kernel rather than an iid limit.
- [Oriented square axes in the Pollock dodecahedral lift](https://github.com/eliottcassidy2000/math/commit/fdaf0354b8d0c2c6d0ea9b7eb972f29993f13221) recover marked neighbors from a geometry that looks unmarked after projection. Here the vertex stabilizer recovers seven literal neighbors from an abstract 35-line Kneser carrier. This is local finite geometry, not an identification of the two constructions or an absolute shtuka.

## Replay

Take the association-scheme [generator](https://github.com/eliottcassidy2000/math/commit/82d0fc387e64688876c42b38a86c4929542398bb) up through the physical permutations `perms`, omitting its final full pair-relation block (start of `{const n=Q.length`). Also copy the prefix of the [Sylow–line replay](https://github.com/eliottcassidy2000/math/commit/8b7c4a4245857db06ef0b75b314e2a7bc6c83397) from `const nn=Q.length` through its definition of `lines`. Append:
```js
const dual=Array.from({length:nn},()=>[]);
for(const [i,L] of lines.entries())for(const v of L)dual[v].push(i);

function basis(rows,other,r,d){
 const D=rows.map(()=>-1);D[r]=0;const Q=[r];
 for(const x of Q)if(D[x]<d)for(const p of rows[x])for(const y of other[p])if(D[y]<0){D[y]=D[x]+1;Q.push(y);}
 const V=Array.from({length:1750},(_,i)=>1n<<BigInt(i)),P=new Map(),B=[];
 for(const i of Q){let x=rows[i].reduce((a,j)=>a|V[j],0n),m=V[i];
 while(x){const j=x&-x,p=P.get(j);if(!p){P.set(j,[x,m]);break;}x^=p[0];m^=p[1];}if(!x)B.push(m);}
 return {Q,B,V,D};
}

const GG=lines.map(r=>r.map(v=>1750+v)).concat(dual);
const ds=GG.map(()=>-1), ways=GG.map(()=>0), queueB=[0];ds[0]=0;ways[0]=1;
for(const i of queueB)if(ds[i]<6)for(const j of GG[i]){
 if(ds[j]<0){ds[j]=ds[i]+1;queueB.push(j);}
 if(ds[j]===ds[i]+1)ways[j]+=ways[i];
}
const bfs=Array.from({length:7},(_,d)=>queueB.filter(i=>ds[i]===d).length);
if(String(bfs)!=="1,4,12,36,108,324,594"||
 queueB.some(i=>ds[i]<6?ways[i]!==1:ways[i]>2))throw Error("BFS");
const short=basis(lines,dual,0,3), combos=[0n];
for(const x of short.B)combos.push(...combos.map(y=>x^y));
const decoded=combos.map(x=>short.V.flatMap((v,i)=>x&v?[i]:[]));
if(String(decoded.map(v=>v.length).sort((a,b)=>a-b))!=="0,35,35,35,68,68,68,103")throw Error("shortening");
const W=decoded.filter(v=>v.length===35);
if(W.some(a=>!a.includes(0)))throw Error("root bit");
const lm=new Map(lines.map((v,i)=>[v.join(","),i]));
const lp=perms.map(g=>lines.map(v=>lm.get(v.map(i=>g[i]).sort((a,b)=>a-b).join(","))));
const left=new Set(W.map(x=>x.join(","))), pools=[];
for(const root of left){
 const seen=new Set([root]),Qw=[root.split(",").map(Number)];
 for(const a of Qw)for(const p of lp){const b=a.map(i=>p[i]).sort((u,v)=>u-v),id=b.join(",");
 if(!seen.has(id)){seen.add(id);Qw.push(b);}}
 for(const x of seen)left.delete(x);
 pools.push(Qw);
}
const lo=new Set([0]);for(const i of lo)for(const g of lp)lo.add(g[i]);
if(lo.size!==1750||String(pools.map(q=>q.length).sort((a,b)=>a-b))!=="50,100")throw Error("orbits");
const Z=pools.find(q=>q.length===50);
const ix=new Map(Z.map((q,i)=>[q.join(","),i]));
const bp=lp.map(g=>Z.map(q=>ix.get(q.map(i=>g[i]).sort((a,b)=>a-b).join(","))));
const equiv=[];
for(let b=0;b<50;b++){const f=Array(50).fill(-1),vid=[0],taken=new Set([b]);f[0]=b;let bad=false;
 for(const u of vid)for(let i=0;i<gs.length;i++){
  const v=gs[i][u],j=bp[i][f[u]];
  if(f[v]<0){if(taken.has(j)){bad=true;break;}f[v]=j;taken.add(j);vid.push(v);}
  else if(f[v]!==j){bad=true;break;}
  if(bad)break;
 }
 if(!bad&&vid.length===50)equiv.push(f);
}
if(equiv.length!==1)throw Error("physical assignment");const f=equiv[0], base=Z[f[0]], neigh=H[0].slice().sort((a,b)=>a-b), mask=[];
for(let a=0;a<7;a++)for(let b=a+1;b<7;b++)for(let c=b+1;c<7;c++)mask.push((1<<a)|(1<<b)|(1<<c));
const id=n=>Array.from({length:n},(_,i)=>i), comp=(a,b)=>b.map(i=>a[i]), inv=a=>{const b=Array(a.length);a.forEach((v,i)=>b[v]=i);return b;};
const vi=[0],T=Array(50);T[0]=[id(50),id(1750)];
for(const i of vi)for(let j=0;j<gs.length;j++){
 const k=gs[j][i];if(!T[k]){T[k]=[comp(gs[j],T[i][0]),comp(lp[j],T[i][1])];vi.push(k);}
}
const Ti=T.map(x=>x.map(inv)), edgeMaps=[];
for(const i of vi)for(let j=0;j<gs.length;j++){
 const k=gs[j][i], a=neigh.map(v=>neigh.indexOf(Ti[k][0][gs[j][T[i][0][v]]])),
 b=base.map(v=>base.indexOf(Ti[k][1][lp[j][T[i][1][v]]]));
 if(a.includes(-1)||b.includes(-1))throw Error("stabilizer");
 const c=mask.map(m=>mask.indexOf(a.reduce((s,v,i)=>m>>i&1?s|(1<<v):s,0)));
 edgeMaps.push([b,c]);
}
const lifts=[];
for(let ini=0;ini<35;ini++){const f=Array(35).fill(-1),Q=[0],U=new Set([ini]);f[0]=ini;let bad=false;
 for(const u of Q){for(const [a,b] of edgeMaps){
  const x=a[u],y=b[f[u]];if(f[x]<0){if(U.has(y)){bad=true;break;}f[x]=y;U.add(y);Q.push(x);}
  else if(f[x]!==y){bad=true;break;}
 }if(bad)break;}
 if(!bad&&Q.length===35)lifts.push(f);
}
if(lifts.length!==1)throw Error("local map not canonical");
for(let i=0;i<35;i++)for(let j=0;j<i;j++){
 const yes=lines[base[i]].some(x=>lines[base[j]].includes(x));
 if(yes!==!(mask[lifts[0][i]]&mask[lifts[0][j]]))throw Error("Kneser adjacency");
}
const blockOf=Array(1750).fill(-1);
for(const [v,b] of f.entries())for(const j of Z[b]){if(blockOf[j]!==-1)throw Error("not a partition");blockOf[j]=v;}
const lookup=lines.map(()=>[]);
for(let j=0;j<1750;j++)for(const t of lines[j])lookup[t].push(j);
const bad=lookup.flatMap((js,t)=>{
 const actual=js.map(i=>blockOf[i]).sort((a,b)=>a-b),[u,v]=E[F[t][2]-350];
 return String(actual)!==String([u,u,v,v])?[[t,actual,u,v]]:[];
});
if(bad.length)throw Error(JSON.stringify(bad.slice(0,4)));
for(let i=0;i<35;i++){
 const inc=lines[base[i]].map(t=>{const [u,v]=E[F[t][2]-350];return neigh.indexOf(u===0?v:u);}).sort((a,b)=>a-b);
 const want=Array.from({length:7},(_,j)=>j).filter(j=>!(mask[lifts[0][i]]>>j&1));
 if(String(inc)!==String(want))throw Error("wrong deleted neighbor");
}
const label=Array(1750);
for(let v=0;v<50;v++)for(let i=0;i<35;i++)
 label[T[v][1][base[i]]]=neigh.flatMap((u,j)=>mask[lifts[0][i]]>>j&1?[T[v][0][u]]:[]).sort((a,b)=>a-b);
const ns=[];
for(const q of pools.find(x=>x.length===100)){
 const cov=new Set(q.map(i=>blockOf[i])),S=H.flatMap((_,i)=>cov.has(i)?[]:[i]);
 if(S.length!==15||S.some(i=>H[i].some(j=>S.includes(j))))throw Error("coclique");
 ns.push(S.join(","));
 for(const i of q){const v=blockOf[i],e=H[v].filter(x=>S.includes(x)).sort((a,b)=>a-b);if(String(e)!==String(label[i]))throw Error([i,v,label[i],e]);}
}
if(new Set(ns).size!==100)throw Error("distinct");
const bv=H.map((_,i)=>1n<<BigInt(i)), invb=new Map(bv.map((b,i)=>[b,i]));
const cl=H.map((row,i)=>bv.reduce((s,b,j)=>i===j||row.includes(j)?s:s|b,0n)), all15=[];
function visit(P,Q){
 if(Q.length===15){all15.push(Q.slice().sort((a,b)=>a-b).join(","));return;}
 const order=[],bound=[];let left=P;
 for(let c=1;left;c++){let M=left;while(M){const x=M&-M,i=invb.get(x);order.push(i);bound.push(c);left^=x;M&=~(x|cl[i]);}}
 for(let j=order.length-1;j>=0;j--){if(Q.length+bound[j]<15)return;const i=order[j];Q.push(i);visit(P&cl[i],Q);Q.pop();P^=bv[i];}
}
visit((1n<<50n)-1n,[]);
if(all15.length!==100)throw Error("not all cocliques");
if(all15.some(s=>!ns.includes(s)))throw Error("coclique enumeration");
function carrier(word){
 const cells=Array.from({length:1750},()=>[]);
 for(const [j,x] of word.entries())for(const p of lines[x])cells[p].push(j);
 const G=word.map(()=>[]);
 for(const q of cells)if(q.length){if(q.length!==2)throw Error("non-binary contact");const[a,b]=q;G[a].push(b);G[b].push(a);}
 return G;
}
const tri=[];for(let a=0;a<7;a++)for(let b=a+1;b<7;b++)for(let c=b+1;c<7;c++)tri.push((1<<a)|(1<<b)|(1<<c));
const KG=tri.map(a=>tri.flatMap((b,i)=>a&b?[]:[i]));
function iso(A,B){
 function all(G){return G.map((_,i)=>{const d=G.map(()=>-1),q=[i];d[i]=0;
  for(const x of q)for(const y of G[x])if(d[y]<0){d[y]=d[x]+1;q.push(y);}return d;});}
 const m=all(A),n=all(B),q=[0],f=A.map(()=>-1),used=new Set([0]);f[0]=0;
 function go(){
  if(q.length===A.length)return true;let i=-1,R=null;
  for(let a=0;a<A.length;a++)if(f[a]<0){
   const z=B.flatMap((_,b)=>!used.has(b)&&q.every(j=>m[a][j]===n[b][f[j]])?[b]:[]);
   if(!z.length)return false;if(!R||z.length<R.length){i=a;R=z;}
  }
  q.push(i);for(const j of R){f[i]=j;used.add(j);if(go())return true;used.delete(j);}q.pop();f[i]=-1;return false;
 }
 return go()?f:null;
}
for(const w of W)if(!iso(carrier(w),KG))throw Error("not Kneser");
const hundred=pools.find(q=>q.length===100), inc100=lines.map(()=>[]);
for(const [i,q] of hundred.entries())for(const j of q)inc100[j].push(i);
if(inc100.some(x=>x.length!==2))throw Error("not a double cover");
const gr=hundred.map(()=>[]);
for(const [a,b] of inc100){gr[a].push(b);gr[b].push(a);}
if(gr.some(x=>x.length!==35||new Set(x).size!==35))throw Error("overlap graph");
const col=gr.map(()=>-1), bb=[0];col[0]=0;
for(const i of bb)for(const j of gr[i]){
 if(col[j]<0){col[j]=1-col[i];bb.push(j);}else if(col[j]===col[i])throw Error("not bipartite");
}
if(bb.length!==100||col.filter(x=>x===0).length!==50)throw Error("coclique halves");

```
