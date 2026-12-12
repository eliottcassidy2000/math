# The exact 45-comparison leave at the q=4 polarity

[Shannon's characteristic-two bound](shannon_quartet_polarity_even_characteristic_leave_20261212.md) leaves the q=4 maximum between 23 and 27 guards. **The maximum is 23**, so among the 160 packable comparisons the least leave is **45**. Exactly **360 labelled maximum packings** occur, in **three free orbits of size 120** under the polarity group. No analogous sharp statement for larger q is claimed.

| Absolute points on each of the 23 selected anchor cycles | Labelled packings | Free orbits |
|---|---:|---:|
| 2 cycles with none, 14 with one, 7 with two |120|1|
| 1 cycle with none, 15 with one, 7 with two |240|2|

In the leave notation (c,b,l,remainder) of Shannon's note these are (3,18,1,23) and (3,16,1,25), respectively. In particular every optimum leaves exactly one comparison incident to the pole, but that saturation is far from sufficient for a small total leave.

## Affine description of the zero-absolute layer

In even characteristic write each nonabsolute point as h+u, where h=[1,1,1] is the pole of the absolute line and u belongs to the two-dimensional alternating plane. Thus h is u=0; ordinary points are u≠0. For the determinant pairing B on that plane, two ordinary points are anchored exactly when B(u,v)=1. An ordinary point u is anchored to its unique absolute point [u].

Take two ordinary labels u,v on distinct radial lines whose comparison is nonanchor. Put them in alternating coordinates u=(1,0), v=(0,a), a not 0 or 1. Their unique ordinary common neighbor is w=(a^(-1),1). An anchor C5 using this marked path and no absolute points must be u–w–v–y–x–u with

    x=(z,1), y=(a^(-1),s), zs=1+a^(-1).

There are q−3 possibilities for z: exclude 0, a^(-1) (x=w), and 1+a^(-1) (y=w). All other points are distinct, and all nonconsecutive pairs are unanchored since a polarity graph has no four-cycle. At q=4 the unique possibility is z=1. By contrast, a comparison between two points of the same radial line has its center absolute and lies on no zero-absolute guard. Hence the twelve zero-absolute guards partition exactly the 60 nonanchor comparisons between ordinary points in distinct directions, with no overlaps. The 30 two-absolute guards pass through the pole, and the other 60 candidates use one absolute point. So the geometry already partitions the candidate bank into 12/60/30, although the packing optimum is not the sum of the separate capacities.

## Exact optimization and symmetry

Build the compatibility graph on its 102 candidate guards: disjoint comparison sets are adjacent. A packing is exactly a clique. At each branch color the remaining compatibility graph greedily into independent sets, so a branch with c colors left can add no more than c guards. The replay keeps all branches that can still reach 23, and checks at leaves that none is bigger. Thus the count is not just a lower-bound witness or a heuristic solution of an integer program. For the quotient, take every determinant-one linear map of the alternating plane and optionally square the field coordinates. These give 120 actual permutations of the guards, as verified by the replay.

They are also the full polarity automorphism group. The five absolute points are recognized by degree, and the pole by its five absolute neighbors. Their induced action has at most 120 elements. The exhibited 120 maps act faithfully on the five directions: a linear fractional map fixing infinity, 0 and 1 is the identity, whereas Frobenius swaps the other two. For a direct check of a possible kernel, suppose an automorphism fixes every direction. Write its permutation of the nonzero coefficients on direction a as f_a. For directions represented by e1,e2,e1+e2, each pair has determinant 1, hence the relations s t=1 force the three permutations equal and commuting with inversion. They are either all the identity or all inversion. For direction e1+omega e2, the relation with e2 again makes its permutation the same; the relation with e1 has product omega^(-1), so evaluating at 1 rules out inversion. The remaining directions are tied to e2 in the same way. Hence the kernel is trivial.

The saturation check shows every optimal packing has trivial stabilizer in this group. This is an exact small-field leave theorem, not a general obstruction to much smaller relative leaves as q grows.

## Replay

Field elements in F4 use the binary representation with reduction by X²+X+1. The search enumerates maximum cliques and their orbits starting only from the polarity equation.

```js
console.log((()=>{

function field(q) {
 if(q===4)return {add:(a,b)=>a^b,mul:(a,b)=>{let z=0; while(b){if(b&1)z^=a;b>>=1;a<<=1;if(a&4)a^=7}return z;}};
 return {add:(a,b)=>(a+b)%q,mul:(a,b)=>a*b%q};
}
function chart(q) {
 const {add,mul}=field(q), V=[];
 for(let a=0;a<q;a++)for(let b=0;b<q;b++)V.push([1,a,b]);for(let a=0;a<q;a++)V.push([0,1,a]);V.push([0,0,1]);
 const n=V.length, d=(u,v)=>u.reduce((s,x,i)=>add(s,mul(x,v[i])),0),a=V.map(u=>V.map(v=>!d(u,v))), A=a.map((r,i)=>r.flatMap((x,j)=>x&&i!==j?[j]:[])),abs=a.map((r,i)=>r[i]),hub=V.findIndex(v=>v.every(x=>x===1));
 const edges=[],idx=Array.from({length:n},()=>new Int32Array(n).fill(-1)),center=[];
 for(let u=0;u<n;u++)for(let v=u+1;v<n;v++)if(!a[u][v]){idx[u][v]=idx[v][u]=edges.length;edges.push([u,v]);center.push(A[u].find(w=>a[v][w]));}
 const C=new Map;
 for(let i=0;i<edges.length;i++){const [u,v]=edges[i],w=center[i];for(const x of A[u])if(x!==w) for(const y of A[v])if(y!==w&&y!==x&&a[x][y]){
  const P=[u,w,v,y,x],E=P.map((z,j)=>idx[z][P[(j+2)%5]]).sort((a,b)=>a-b);if(E[0]>=0)C.set(E.join(),E);
 }}
 const H=[...C.values()],I=edges.map(()=>[]);H.forEach((e,i)=>e.forEach(v=>I[v].push(i)));return {n,edges,center,H,I,abs,hub};
}

const t=chart(4),n=t.H.length;
const bit=j=>1n<<BigInt(j),F=(1n<<BigInt(n))-1n,A=t.H.map((L,i)=>t.H.reduce((s,M,j)=>s|(i!==j&&M.every(x=>!L.includes(x))?bit(j):0n),0n));
const ix=new Map(A.map((_,j)=>[bit(j),j]));


const {mul}=field(4),add=(x,y)=>x^y,V=[];
for(let a=0;a<4;a++)for(let b=0;b<4;b++)V.push([1,a,b]);for(let a=0;a<4;a++)V.push([0,1,a]);V.push([0,0,1]);
const pos=new Map(V.map((v,i)=>[v.join(),i])),Eid=new Map(t.edges.map((e,i)=>[e.join(),i])),Gid=new Map(t.H.map((e,i)=>[e.join(),i]));
function norm(v){let a=v.find(Boolean);return v.map(x=>mul(x,mul(a,a)));}
const maps=[];
for(let a=0;a<4;a++)for(let b=0;b<4;b++)for(let c=0;c<4;c++)for(let d=0;d<4;d++)if((mul(a,d)^mul(b,c))===1)for(let f=0;f<2;f++){
 let X=V.map(v=>{
  if(f)v=v.map(x=>mul(x,x));
  let s=v[0]^v[1]^v[2],x=v[1]^s,y=v[2]^s,u=mul(a,x)^mul(b,y),w=mul(c,x)^mul(d,y);
  return pos.get(norm([s^u^w,s^u,s^w]).join());
 });
 let Z=t.edges.map(([u,v])=>Eid.get([X[u],X[v]].sort((x,y)=>x-y).join()));
 let Y=t.H.map(G=>Gid.get(G.map(e=>Z[e]).sort((x,y)=>x-y).join()));
 if(Y.some(y=>y===undefined))throw Error("not a guard automorphism");
 maps.push(Y);
}
const used=new Set(),orbits=[];
function addOrbit(R){
 const id=R.slice().sort((a,b)=>a-b).join();if(used.has(id))return;
 const W=new Set(maps.map(X=>R.map(i=>X[i]).sort((a,b)=>a-b).join()));
 for(const w of W)used.add(w);
 orbits.push([W.size,R.slice()]);
}
let nodes=0,count=0,paths=[],hist={},spect={},example={};
const type=t.H.map(G=>new Set(G.flatMap(e=>t.edges[e]).filter(v=>t.abs[v])).size);
function hit(){
 count++;addOrbit(paths);const y=[0,0,0];for(let j of paths)y[type[j]]++;
 hist[y]=(hist[y]||0)+1;example[y]??=paths.slice();
 const S=new Set(paths.flatMap(j=>t.H[j])),d=t.edges.map((_,i)=>+!S.has(i));
 const l=[0,0,0,0];for(let i=0;i<d.length;i++)if(d[i]){
  const [u,v]=t.edges[i];l[t.abs[u]&&t.abs[v]?0:t.abs[u]||t.abs[v]?1:u===t.hub||v===t.hub?2:3]++;
 }
 spect[l]=(spect[l]||0)+1;
}
function search(P,d){
 nodes++;
 if(!P){if(d>23)throw Error("packing larger than 23");if(d===23)hit();return;}
 let list=[],bounds=[],c=0,Q=P;
 while(Q){let W=Q;c++;while(W){
  let y=W&-W,j=ix.get(y);list.push(j);bounds.push(c);Q^=y;W&=Q&~A[j];
 }}
 for(let i=list.length-1;i>=0;i--){
  if(d+bounds[i]<23)return;
  let j=list[i];paths.push(j);search(P&A[j],d+1);paths.pop();P^=bit(j);
 }
}
search(F,0);
return {nodes,count,hist,spect,example,orbits,groupSize:maps.length};

})());
```
