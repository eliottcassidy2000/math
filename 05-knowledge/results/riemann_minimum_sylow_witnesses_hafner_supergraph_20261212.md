# The 150 minimum Sylow witnesses recover Hafner’s supergraph

The [150 minimum binary line witnesses](https://github.com/eliottcassidy2000/math/commit/d01055bfb9a0fdbe0ac38f5727176e35da180c84) have an intrinsic overlap graph R: join two witnesses when they share one retained line. **From R alone one recovers Hafner’s 150-vertex supergraph K and all 1,750 retained lines as marked triples of witnesses.** Thus the Hoffman–Singleton vertex and coclique charts can be read directly from the shortest parity cancellations, with no original chart names supplied. This recovers a known graph from a different carrier; it is not a claim to have discovered K.

## Two walks find the charts

There are three partitions of the 1,750 lines into 50 witnesses each. Every witness overlaps 35 witnesses in each of the other two parts and none in its own. Thus two witnesses in the same part share at least 40 R-neighbors, whereas a cross-part pair shares at most 35. The threshold on R² recovers the partition intrinsically. The complete pair census is
```
type                         valency    (R²)uv    (K²)uv
same witness                    1         70         37
same part, adjacent in K        7         40          0
same part, nonadjacent in K    42         50         11
different parts, disjoint      30         28          8
different parts, overlap       70         23          9
```
Use R²=40 for the internal edges of K and R²=28 for its cross edges. Under the physical labels, the internal edges are the original Hoffman–Singleton edges or disjointness of cocliques in one family. The cross edges are vertex membership in a coclique, or intersection of size eight between opposite coclique families. The replay checks these equalities on every pair. These are exactly the construction in [Hafner, *On the Graphs of Hoffman–Singleton and Higman–Sims*, §7](https://www.math.auckland.ac.nz/~hafner/his.pdf#page=16); the two coclique families are the original disjointness components, recovered here via overlap. Conversely, R is the entrywise test K²=9.

In fact the signed ordinary walk read is
```
6370000 K = 12740000 I − 9374750 R − 665475 R² − 2560 R³ + 209 R⁴.
```
The R bands −35,−10,0,5,70 have dimensions 2,21,84,42,1, respectively. All occur, so the displayed degree-four read is unique below degree five, and degree three does not suffice for an ordinary polynomial in R. The entrywise two-walk test is strictly different.

## Recover the actual triples, not just their pair overlaps

The overlap graph has 40,250 triangles, of which only 1,750 are retained lines. For an R-triangle {u,v,w}, look at the **seven neighbors of u inside its K chart**. Intersect that set separately with the K-neighbors of v and w. The triangle is a retained line exactly when the two intersections agree. The test works at any of its three vertices; exact replay compares all triangles with the physical line set.

At a physical vertex star u, these intersections are precisely the two triples S_v∩N(u) and S_w∩N(u) read from the opposite cocliques. The line criterion says they are the *same* neighbor triple, which is the original mark in the 35-line Kneser dictionary. Thus the intrinsic test recovers the neighbor matchings in the 150-vertex chart, not just the cross adjacency or the size of each fiber.

## A second triangle lattice is saturated

Let B be the 150×1750 witness-versus-line incidence (one object per chart per column). Then BBᵀ=35I+R, so its rational image has dimension 148 and is the equal-mass subspace for the three charts. This time the **integer** column span is saturated. The nonzero Gram bands are 25,35,40,105; outside 2,3,5,7 the Gram projector away from its zero band is integral locally, proving no rank loss there. Direct elimination gives rank 148 also at each of 2,3,5,7. Thus every integer demand with equal chart sums has a **signed** integer lift in this new triangle chart. No nonnegative semigroup normality is asserted. The distinction from the separate square Sylow–line map, which loses one bit, is exact.

## Archive connections

- [Pollock’s Petersen square-overlap atlas](https://github.com/eliottcassidy2000/math/commit/11e1a0cec85e000a34bb0508f80a637bdb8266a3) distinguishes pair overlap from the ordering of the retained marks. Here most overlap triangles are spurious until the two marked triples agree.
- [Legal tournament contacts and the adjacency resolvent](https://github.com/eliottcassidy2000/math/commit/7093684c7152c4e5218bf0f70952680d37bff18c) recover a matrix via walks and compare algebraic reads. The present degree-four ordinary read and two-step entrywise read give a literal finite instance of that distinction.
- [Exact prime-pair wheel survivors](https://github.com/eliottcassidy2000/math/commit/eb10945c7957d929176ec20f933f245088813b06) keep aggregate balance and exact certificate separate. Here chart balance describes the rational image, while the four modular tests independently certify the integer one. Neither incidence construction supplies global absolute-shtuka glue.

## Replay

Append to the complete [minimum witness replay](https://github.com/eliottcassidy2000/math/commit/d01055bfb9a0fdbe0ac38f5727176e35da180c84), which defines the two physical orbits and the line-to-vertex assignment `blockOf`.
```js
const all=pools.flat(), C=lines.map(()=>[]);
for(const [i,b] of all.entries())for(const l of b)C[l].push(i);
const R=all.map(()=>new Set());for(const S of C){
 if(S.length!==3)throw Error("cover");
 for(const i of S)for(const j of S)if(i!==j)R[i].add(j);
}
const rw=(i,j)=>[...R[i]].reduce((k,x)=>k+Number(R[j].has(x)),0);
const types=new Map();
function type(i,j){return i===j?0:rw(i,j)>35?(rw(i,j)===40?1:2):R[i].has(j)?4:3;}
const tbl=all.map((_,i)=>all.map((_,j)=>type(i,j)));
const K=all.map((_,i)=>new Set(all.flatMap((_,j)=>[1,3].includes(tbl[i][j])?[j]:[])));
for(let i=0;i<150;i++)for(let j=0;j<150;j++){
 const k=tbl[i][j],w=rw(i,j),v=[...K[i]].reduce((k,x)=>k+Number(K[j].has(x)),0);
 if(!types.has(k))types.set(k,new Set());types.get(k).add([w,v].join(","));
}
const val=Array.from({length:5},(_,k)=>tbl[0].filter(x=>x===k).length);
const RM=val.map(()=>null),KM=val.map(()=>null);
for(let i=0;i<150;i++){
 const r=val.map(()=>0),k=val.map(()=>0);for(const j of R[i])r[tbl[0][j]]++;for(const j of K[i])k[tbl[0][j]]++;
 if(RM[tbl[0][i]]&&String(RM[tbl[0][i]])!==String(r))throw Error("R quotient");
 if(KM[tbl[0][i]]&&String(KM[tbl[0][i]])!==String(k))throw Error("K quotient");
 RM[tbl[0][i]]=r;KM[tbl[0][i]]=k;
}
const familyData=all.map(G=>new Set(G.map(i=>blockOf[i])));
const stars=all.map(G=>Z.findIndex(Q=>Q===G));
const fromPhy=new Map(f.map((i,v)=>[i,v]));
for(let i=0;i<150;i++)for(let j=0;j<i;j++){
 const v=fromPhy.get(stars[i]),w=fromPhy.get(stars[j]);let yes;
 if(v!==undefined&&w!==undefined)yes=H[v].includes(w);
 else if(v!==undefined||w!==undefined)
  yes=v!==undefined?!familyData[j].has(v):!familyData[i].has(w);
 else{
  const count=H.filter((_,u)=>!familyData[i].has(u)&&!familyData[j].has(u)).length;
  yes=tbl[i][j]<3?count===0:count===8;
 }
 if(yes!==K[i].has(j))throw Error("Hafner identification");
}
const own=all.map((_,i)=>all.flatMap((_,j)=>tbl[i][j]===1?[j]:[]));
const words=new Set(C.map(q=>q.join(","))),recovery=new Set();
let triangles=0;
for(let a=0;a<150;a++)for(const b of R[a])if(b>a)for(const c of R[a])if(c>b&&R[b].has(c)){
 triangles++;const q=[a,b,c],k=q.join(","), vs=q.map((x,i)=>{
  const [y,z]=q.filter((_,j)=>j!==i);
  return own[x].filter(w=>K[y].has(w)).join(",")===own[x].filter(w=>K[z].has(w)).join(",");
 });
 if(vs.some(x=>x!==words.has(k)))throw Error([k,vs]);
 if(vs[0])recovery.add(k);
}
if(recovery.size!==1750)throw Error("lost line");
function coeffRank(rows,n,p) {
 const piv=Array(n).fill(null);
 const inv=Array.from({length:p},(_,i)=>Array.from({length:p},(_,j)=>j).find(j=>i*j%p===1));
 let count=0;
 for(const row of rows){
 const a=new Uint8Array(n);for(const k of row)a[k]=1;
 for(let i=0;i<n;i++)if(a[i]){
  const v=piv[i];if(!v){const t=inv[a[i]];for(let j=i;j<n;j++)a[j]=a[j]*t%p;piv[i]=a;count++;break;}
  const t=a[i];for(let j=i;j<n;j++)a[j]=(a[j]+p-(t*v[j])%p)%p;
 }
 }return count;
}
if(String(val)!=="1,7,42,30,70"||triangles!==40250)throw Error("pair census");
if([2,3,5,7].some(p=>coeffRank(C,150,p)!==148))throw Error("saturation");
const rr=[-35,-10,0,5,70], known=[2,21,84,42,1];
const cf=[12740000,-9374750,-665475,-2560,209];
function act(v){return R.map(w=>[...w].reduce((s,i)=>s+v[i],0));}
for(let r=0;r<150;r++){
 const v=all.map((_,i)=>+(i===r));let f=v.map(()=>0);
 for(let i=cf.length-1;i>=0;i--)f=act(f).map((x,j)=>x+cf[i]*v[j]);
 if(f.some((x,i)=>x!==6370000*Number(K[r].has(i))))throw Error("decoder");
 let d=v;
 for(const a of rr){const x=act(d);d=x.map((v,i)=>v-a*d[i]);}
 if(d.some(Boolean))throw Error("spectrum");
}
for(const [i,r] of rr.entries()){
 let x=all.map((_,i)=>+(i===0)),q=1;
 for(const a of rr)if(a!==r){const y=act(x);x=y.map((v,k)=>v-a*x[k]);q*=r-a;}
 if(150*x[0]!==known[i]*q)throw Error("multiplicity");
}
```
