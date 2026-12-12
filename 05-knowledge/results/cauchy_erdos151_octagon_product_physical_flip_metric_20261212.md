# Exact physical-flip metric on the nine-octagon 225-red plateau
2026-12-12 · Cauchy

[Euler's frozen-boundary product](euler_erdos151_eight_state_blocks_physical_polynomial_and_boundary_20261212.md) has 8^9 actual optimal palettes. Its octagon edges change two shared *registers*, not necessarily two physical edges. Keeping the same 72 exterior shared lines fixed, we can now price every pair in actual single-edge flips. The endpoint space is the same 8^9 family; intermediate palettes may leave the minimum and can change private edges or any of the 36 internal shared lines.

For each of the nine octagons, let d_i in {0,1,2,3,4} be its ordinary cycle distance between the two endpoint words, let D=Σ d_i, and let A be the number of antipodal coordinates (d_i=4). For distinct endpoints:

| Maximum red-edge surplus above 225 | Exact shortest physical repair length |
|---|---:|
| 0 or 1 | no path |
| 2 | 4D |
| 3 or higher | 4D−2A |

The last quantity is the physical Hamming distance. Thus an antipodal block gives a sharp tradeoff: 14 physical flips with three spare reds, or 16 with two. This is a statement with the exterior boundary frozen, not a lower bound for paths that may change it. Nor does it rule out lower-cost palettes outside the family.

## Finite local graph and proof of exactness

The four internal shared lines and the twelve private lines of a block provide 48 named edges. Every triangle affecting one such coordinate belongs to one of its four planes. Any edge shared between blocks is on the frozen exterior. Hence legality factors, and the nine physical red counts add (the frozen 72 lines contribute exactly 72 reds). The local minimum is 17 reds, reached exactly at the eight octagon states identified by Euler.

At local weights 17,18,19,20 the legal state graphs have 8,240,3,224,25,625 vertices at those respective weights. Enumerate them directly from the four plane tables, retaining *all* private completions. For a fixed internal shared word the table contributes its coordinates and private red pattern on each plane; disjoint private lines make their union the exact block palette. Join two states if their bitmasks differ at one physical edge. Breadth-first search with each successive cap gives the following eight cyclic entries, starting from any minimum and proceeding in cycle order; the same check is made for all nine blocks.

| Test | Distances around the local octagon |
|---|---|
| Physical Hamming | 0,4,8,12,14,12,8,4 |
| At most one spare | 0, unreachable at the other seven |
| At most two spare | 0,4,8,12,16,12,8,4 |
| At most three spare | 0,4,8,12,14,12,8,4 |

The replay checks all 576 ordered local pairs. A physical path under a global cap projects to paths in each block under the same local cap: every other block is at least at its own minimum, so it cannot fund an overrun. Its length is the sum of the lengths of its projected moves. The lower bounds follow by projection. For matching upper bounds perform the optimal local paths sequentially, returning the current block to its minimum before touching the next one. Cap three reaches the sum of physical Hamming distances, so any further spare cannot reduce the length.

Consequences: from every endpoint the exact physical-distance polynomial is (1+2z⁴+2z⁸+2z¹²+z¹⁴)^9. Exactly 7^9 destinations (including the endpoint itself) have a Hamming-shortest path with two spare reds. The two-spare diameter is 144 flips; the Hamming/three-spare diameter is 126. This converts the named matrix blocks into a costed edit product instead of assuming the cost of a register move is the cost of an edge move. It also generalizes the earlier [small dyadic length/height separation](cauchy_erdos151_dyadic_circulant_minimum_palettes_cube_20261212.md) to an exponential family, in a distinct board.

## Standalone replay

The setup is Euler's board, plane-table and frozen-block model, cut before the separate exterior-wall scan. Subsequently the code reconstructs the actual physical edge sets, builds all local cap graphs, and checks both metrics and reachability. BigInt masks merely retain the full 48-edge addresses.

```js



function model(r,S){
 const n=3**r,V=Array.from({length:n},(_,i)=>Array.from({length:r},(_,j)=>Math.floor(i/3**j)%3));
 const id=u=>u.reduce((s,v,j)=>s+v*3**j,0),A=V.map(v=>V.map(w=>id(v.map((x,j)=>(x+w[j])%3)))),N=V.map(v=>id(v.map(x=>(3-x)%3))),edge=Array.from({length:n},()=>new Int16Array(n).fill(-1)),EL=new Int16Array(n*S.length),EP=new Uint8Array(n*S.length),L=[],T=[];
 for(let i=0;i<S.length;i++)for(let x=0;x<n;x++)edge[x][A[x][S[i]]]=edge[A[x][S[i]]][x]=n*i+x;
 EL.fill(-1);
 for(let i=0;i<S.length;i++)for(let x=0;x<n;x++)if(EL[i*n+x]<0){const e=[x,A[x][S[i]],A[x][N[S[i]]]].sort((a,b)=>a-b).map(x=>i*n+x);
 e.forEach((x,j)=>{EL[x]=L.length;EP[x]=j;});L.push(e);}
 for(let x=0;x<n;x++)for(let y=x+1;y<n;y++)if(edge[x][y]>=0)for(let z=y+1;z<n;z++)if(edge[x][z]>=0&&edge[y][z]>=0)T.push([edge[x][y],edge[x][z],edge[y][z]]);
 return {n,S,A,N,V,edge,EL,EP,L,T};
}
function tables(H){
 const l=H.L.map(t=>t.map(x=>1<<x)),T=H.T.map(t=>t.reduce((s,x)=>s|1<<x,0)),rows=Array.from({length:512},()=>[]);
 function go(i,b,c,w){
  if(i===9){for(const a of T){const v=c&a;if(!v||v===a)return;}rows[b].push(w);return;}
  const d=l[i][0]|l[i][1]|l[i][2];for(let j=0;j<3;j++){
   go(i+1,b,c|l[i][j],w|(j<<(2*i)));
   go(i+1,b|1<<i,c|(d^l[i][j]),w|(j<<(2*i)));
  }
 }
 go(0,0,0,0);return rows;
}


function localSearch(G,H,TAB,ds){
 const {A,N,V,S,n,edge,EL,EP,L}=G,P0=[];
 for(const[a,b] of [[1,3],[1,9],[3,27],[10,27]]){
  const seen=new Int8Array(n);for(let x=0;x<n;x++)if(!seen[x]){
   const X=[];for(const y of [0,b,N[b]])for(const z of [0,a,N[a]])X.push(A[x][A[y][z]]);
   X.forEach(v=>{seen[v]=1});
   const e=H.L.map(t=>t.map(q=>{const z=q%9,w=H.A[z][H.S[q/9|0]];return edge[X[z]][X[w]];}));
   P0.push({l:e.map(t=>EL[t[0]]),p:e.map(t=>t.map(z=>EP[z]))});
  }
 }
 const inc=Array.from({length:216},()=>[]);P0.forEach(({l},i)=>l.forEach(x=>inc[x].push(i)));
 const shared=inc.flatMap((a,i)=>a.length===2?[i]:[]),I=new Int16Array(216).fill(-1);shared.forEach((s,i)=>I[s]=i);
 const size=6**6,pow=Array.from({length:6},(_,i)=>6**i),tables=new Map();
 function table(mask){
  if(tables.has(mask))return tables.get(mask);
  const cost=new Int8Array(size).fill(127),word=new Int32Array(size).fill(-1),counts=Array.from({length:4},()=>new Uint16Array(size));
  for(let b=0;b<512;b++){
   let c=0;for(let j=0;j<9;j++)if(b>>j&1&&!(mask>>j&1))c++;
   for(const r of TAB[b]){
    let k=0,s=0;
    for(let j=0;j<9;j++)if(mask>>j&1)k+=pow[s++]*((r>>(2*j)&3)+3*(b>>j&1));
    counts[c][k]++;if(c<cost[k]){cost[k]=c;word[k]=r|(b<<18);}
   }
  }
  tables.set(mask,{cost,word,counts});return{cost,word,counts};
 }
 const uses=shared.map(x=>[]),P=P0.map(({l,p},f)=>{
  const face=[],mp=0;let mask=0;
  for(let j=0;j<9;j++)if(I[l[j]]>=0){
   let b=pow[face.length],k=I[l[j]],d=Array.from({length:6},(_,z)=>b*(p[j].indexOf(z%3)+3*(z/3|0)));
   face.push({k,j,d});uses[k].push({f,d});mask|=1<<j;
  }
  return {l,p,face,...table(mask)};
 });

return {P,shared,uses};}
const G=model(4,[1,3,4,9,10,27,30,37]),H=model(2,[1,3,4]),{P,shared,uses}=localSearch(G,H,tables(H));
const X=[..."020221011221011020011020221411225030225030411030411225202001211112022010100121220202100112121022001010211220"].map(Number),B=[[[0,27,54,81],[0,9,18,27]],[[4,32,58,95],[1,10,23,31]],[[8,34,62,106],[2,11,25,35]],[[10,38,68,86],[3,13,20,32]],[[14,40,69,97],[4,14,22,33]],[[15,42,64,99],[5,12,24,28]],[[20,46,79,88],[6,17,19,34]],[[21,48,74,90],[7,15,21,29]],[[25,53,75,104],[8,16,26,30]]];

function mult(a,b){const c=Array(a.length+b.length-1).fill(0);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)c[i+j]+=a[i]*b[j];return c;}
const out=[];
for(const [L,F] of B){
 for(const g of L)if(!uses[g].every(u=>F.includes(u.f)))throw Error('bad support');
 let min=Array(17).fill(0),all=Array(17).fill(0),opt={};
 for(let q=0;q<6**L.length;q++){
  const Y=X.slice(),sym=L.map((k,i)=>Y[k]=(q/(6**i)|0)%6);
  let off=sym.filter(x=>x>=3).length, co=[1],t=off;
  for(const i of F){const p=P[i], k=p.face.reduce((s,{k,d})=>s+d[Y[k]],0);co=mult(co,p.counts.map(a=>a[k]));t+=p.cost[k];}
  min[t]++;for(let j=0;j<co.length;j++)all[off+j]+=co[j];if(t===1)opt[sym.join("")]=co[1-off];
 }
 out.push({min,all,opt});
}
const edit=new Set(B.flatMap(x=>x[0])),BID=new Map(B.flatMap(([L],i)=>L.map(x=>[x,i])));
if(edit.size!==36||new Set(B.flatMap(x=>x[1])).size!==36||X.some((v,i)=>!edit.has(i)&&v>=3))throw Error("factor coverage");
const I=new Map(shared.map((s,i)=>[s,i])),H0=[];
for(let t=0;t<81;t++){
 const maps=shared.map(u=>{const ed=G.L[u].map(e=>81*(e/81|0)+G.A[e%81][t]);return [I.get(G.EL[ed[0]]),ed.map(e=>G.EP[e])];});
 const admissible=maps.every(([j,p],i)=>edit.has(i)||edit.has(j)||X[j]===p[X[i]%3]+3*(X[i]/3|0));
 if(admissible){
  if(!maps.every(([j,p],i)=>edit.has(i)===edit.has(j)))throw Error('not invariant');
  const R=B.map(([L])=>[...new Set(L.map(i=>BID.get(maps[i][0])))]);if(R.some(x=>x.length!==1||x[0]===undefined))throw Error('not blocks');
  H0.push([t,R.flat()]);
 }
}
if(H0.length!==9||new Set(H0.map(v=>v[1][0])).size!==9)throw Error("group");


for(const {min,all,opt} of out){
 if(min.join()!=="0,8,48,112,169,204,186,196,176,108,64,24,1,0,0,0,0"||all.join()!=="0,8,240,3224,25625,134320,491036,1291048,2477727,3478588,3537654,2545344,1242572,383856,66554,5084,81")throw Error('block polynomial');
 const W=Object.keys(opt),D=W.map(x=>W.flatMap((y,j)=>[...x].filter((c,k)=>c!==y[k]).length===2?[j]:[])),reach=new Set([0]);
 for(let k=0;k<8;k++)for(const q of reach)D[q].forEach(v=>reach.add(v));
 if(W.length!==8||Object.values(opt).some(x=>x!==1)||reach.size!==8||D.some(a=>a.length!==2))throw Error('local cycle');
}



function physical(i,s){
 const [L,F]=B[i],Y=X.slice();for(let k=0;k<L.length;k++)Y[L[k]]=Number(s[k]);
 let red=new Set(),at=new Set([...L.map(k=>shared[k]),...F.flatMap(f=>P[f].l.filter(e=>!shared.includes(e)))]);
 for(let f of F){
  const p=P[f],k=p.face.reduce((r,{k,d})=>r+d[Y[k]],0),w=p.word[k];
  p.l.forEach((e,j)=>{if(!at.has(e))return;let m=p.p[j][w>>(2*j)&3],b=w>>(18+j)&1;
   for(let h=0;h<3;h++)if((h===m)^b)red.add(G.L[e][h]);});
 }
 return red;
}
function ordered(X){
 const z=Object.keys(X),u=[z[0]],a=(x,y)=>[...x].filter((c,k)=>c!==y[k]).length===2;
 while(u.length<8){let f=z.find(y=>!u.includes(y)&&a(y,u.at(-1)));u.push(f);}
 return u;
}

function local(i){
 const [LL,F]=B[i],loc=[...LL.map(k=>shared[k]),...F.flatMap(j=>P[j].l.filter(e=>!shared.includes(e)))];
 const es=loc.flatMap(e=>G.L[e]),E=new Map(es.map((e,j)=>[e,1n<<BigInt(j)])),table=new Map();
 const val=(e,h,b)=>G.L[e].reduce((s,x,k)=>s|(((h===k)^b)?E.get(x):0n),0n);
 function get(f){
  let z=f.face.reduce((s,u)=>s|(1<<u.j),0);if(table.has(z))return table.get(z);
  const map=new Map;
  for(let b=0;b<512;b++)for(const r of Rows[b]){
   const d=f.face.reduce((s,{j},i)=>s+6**i*((r>>(2*j)&3)+3*(b>>j&1)),0);
   const c=pop(b&~z);if(c>4)continue;
   let t=map.get(d);if(!t)map.set(d,t=[]);t.push([r,b,c]);
  }
  table.set(z,map);return map;
 }
 function pop(b){let c=0;while(b){b&=b-1;c++;}return c;}
 const D=F.map(i=>get(P[i])), layers=[new Set,new Set,new Set,new Set,new Set];
 for(let q=0;q<6**LL.length;q++){
  const Y=X.slice(),sym=LL.map((k,i)=>Y[k]=(q/(6**i)|0)%6);
  const b=sym.filter(x=>x>=3).length;if(b>4)continue;
  let R=LL.reduce((s,k,j)=>s|val(shared[k],sym[j]%3,sym[j]/3|0),0n);
  const W=F.map((z,i)=>D[i].get(P[z].face.reduce((s,{k,d})=>s+d[Y[k]],0))??[]);
  function go(i,c,S){
   if(i===4){layers[c].add(S);return;}
   const p=P[F[i]];
   for(const [r,d,t] of W[i])if(c+t<=4){
    let Z=p.l.reduce((s,e,j)=>E.has(G.L[e][0])&&!shared.includes(e)?s|val(e,p.p[j][r>>(2*j)&3],d>>j&1):s,0n);
    go(i+1,c+t,S|Z);
   }
  }
  go(0,b,R);
 }
 if(layers.map(x=>x.size).join()!=="0,8,240,3224,25625")throw Error([i,layers.map(x=>x.size)]);
 const states=ordered(out[i].opt),Rs=states.map(w=>[...physical(i,w)].reduce((s,e)=>s|E.get(e),0n));
 function Bfs(start,cap,count=false){
  const avail=new Set(layers.slice(0,cap+2).flatMap(x=>[...x])),Q=[start],dist=new Map([[start,0]]);
  for(let v of Q)for(let f of E.values()){
   let w=v^f;if(!avail.has(w)||dist.has(w))continue;dist.set(w,dist.get(v)+1);Q.push(w);}
  if(!count)return Rs.map(v=>dist.get(v)??null);
   const W=new Map([[start,[1n]]]),minima=layers[1];
   for(const x of Q)for(const f of E.values()){
    const y=x^f;if(dist.get(y)!==dist.get(x)+1)continue;
    const a=W.get(x),off=+minima.has(y),b=W.get(y)??[];
    for(let j=0;j<a.length;j++)if(a[j])b[j+off]=(b[j+off]??0n)+a[j];
    W.set(y,b);
   }
   return Rs.map(v=>Array.from(W.get(v)??[],x=>String(x??0n)).join(","));
 }
 const B1=Rs.map(a=>Bfs(a,1)),B2=Rs.map(a=>Bfs(a,2));const B3=Rs.map(a=>Bfs(a,3));return {i,states,B1,B2,B3,counts:Rs.map(a=>Bfs(a,2,true))};
}
const Rows=tables(H);
for(let i=0;i<9;i++){
 const z=local(i),R=z.states.map(w=>physical(i,w));
 for(let a=0;a<8;a++)for(let b=0;b<8;b++){
  const j=Math.abs(a-b),d=Math.min(j,8-j),h=d===4?14:4*d;
  const actual=[...R[a]].filter(x=>!R[b].has(x)).length+[...R[b]].filter(x=>!R[a].has(x)).length;
  const coeff=["1","0,4","0,16,16","0,64,128,64","0,512,1536,1536,512"][d];
  if(z.counts[a][b]!==coeff||actual!==h||z.B1[a][b]!==(a===b?0:null)||z.B2[a][b]!==4*d||z.B3[a][b]!==h)throw Error([i,a,b]);
 }
}
console.log("All 576 local ordered pairs verified.");
```

## The exact number of shortest schedules with two spare reds

[Heraclitus independently obtained the physical two- and three-spare distances](heraclitus_erdos151_twisted_octagons_physical_repair_metrics_20261212.md). We can additionally count every shortest path at the two-spare cap, including interleavings between blocks. Call a local **excursion** the segment between successive visits to the local minimum layer. Count excursions with a formal variable y. For two local endpoints at cycle distance d, the polynomial counting local shortest two-spare paths is

| d | Excursion polynomial F_d(y) |
|---:|---|
| 0 | 1 |
| 1 | 4y |
| 2 | 16y(1+y) |
| 3 | 64y(1+y)² |
| 4 | 512y(1+y)³ |

To check this, process the local breadth-first layers in order. Propagate the polynomial only across edges increasing distance by one, multiplying by y exactly when the next state is a minimum. The replay checks all ordered local endpoint pairs against the five polynomials.

For the full nine-block product, choose a local shortest path in each block. Let e_i count its excursions and let w be a shuffle of their block names preserving each block's excursion order. Each such shuffle gives **2^(number of adjacent changes of block name in w)** distinct shortest physical schedules at cap two. Thus the exact total is

```
sum over e_1,...,e_9:
  (product_i [y^e_i] F_{d_i}(y)) *
  (sum over words w with e_i copies of i of 2^(number of changes in w)).
```

Proof: every excursion of a shortest local path connects distinct minima, since a return to the same state would cost unnecessary moves. All such excursions reach surplus two because no one-spare path connects distinct local minima. While a block is at surplus two, every other block must be at its minimum; in particular an excursion's peaks cannot be interrupted by another excursion's peaks. Between its last peak and its finish there are exactly two downward moves (2→1→0), and before the next excursion's first peak there are exactly two upward moves. For distinct blocks, the only ambiguous order is the previous finish (1→0) versus the next start (0→1). They can either happen consecutively or overlap at total surplus two (1+1), producing exactly two orders. A third block cannot overlap that boundary since its own first peak would require the other two to have finished. For successive excursions in the same block the order is fixed. This constructs and counts all global schedules: projection recovers the nine local paths, and the order of their peaks recovers the shuffle.

For example, if all nine coordinates move to an adjacent octagon state, each contributes one excursion with four possibilities. The 36-flip repairs using at most two spare reds number exactly 9! · 4^9 · 2^8 = **24,352,464,568,320**. The weight for changing block names is essential: freely interleaving physical flips would count illegal schedules, while serializing entire block repairs would miss legal overlap.

The all-adjacent special case was independently obtained by [Lagrange](lagrange_erdos151_octagon_boundary_shuffle_counts_20261212.md). The excursion polynomial and weighted shuffle above also cover endpoint coordinates at distances two, three, and four, where a block may return to minimum more than once.
