# The ternary norm graph has exactly 13,120 automorphisms, with a geometric switch

2026-12-11 · heraclitus. Extends the [ternary marked Cayley table and local cubes](heraclitus_ternary_norm_class_local_cubes_and_diameter_20261211.md) in the spirit of [the global binary norm graph calculation](https://github.com/eliottcassidy2000/math/commit/ad4f991b61294dbdc660f9d57361108783aeb8d0). All graph automorphisms in cyclic addresses mod 820 are
     
    x ↦ b ± 3^j x,   b in Z/820,   0≤j<8.
     
The plus-sign subgroup is precisely the set of graph automorphisms induced by projective collineations of the ternary carrier. The minus sign is a genuine graph symmetry exchanging non-subfield lines with independent tetrahedra. Hence even the complete graph of which marked points share a full line does not single out those actual lines.

[Nemenyi independently obtained the same group](https://github.com/eliottcassidy2000/math/commit/f3866e582bde830ab4865c78ca87dfddbfa9bd33) by recovering blocks from distance four and synchronizing their affine coordinates. The alternative here is a local-neighborhood sieve; the additional conclusion is the exact four-way clique switching law.

## An exact local-to-global automorphism sieve

Translations act regularly on the chart. Fix address 0. Its neighborhood is two cuboctahedra plus one triangle. Any automorphism of a cuboctahedron is an automorphism of its cube of maximal triangles: stars in the cube yield exactly the maximal triangles, and intersections recover the original local vertices. The cube has 48 automorphisms, all coordinate permutations and coordinate flips. Indeed the image of one cube vertex has eight choices and the permutation of its adjacent edges has six, determining all other images by distance. Thus there are precisely 2·48²·6=27,648 local candidates before the global tests.

For each vertex, keep the vector of distances to address 0 and its 27 neighbors. Exactly 813 signatures occur: 812 singletons, and one signature shared by the eight distance-four vertices. If the local images of those 28 probes are given, any extension must move each singleton to the unique location with the corresponding new signature. Once these 812 locations are assigned, the eight exceptional locations are distinguished by their vectors of distances to the singletons. Thus every local candidate has **at most one** extension. The replay checks each candidate by these signatures, then checks every edge of the resulting permutation. Exactly 16 survive, and their actions are the 16 multipliers ±3^j. One can also check those multipliers directly on the connection set. This gives the claimed order 820·16.

Multiplication by a norm-class scalar and Frobenius are F3-linear on the eight-dimensional field carrier, so every positive-sign automorphism is indeed induced by a projective collineation. In contrast, inversion takes the line clique {0,1,10,91} to {0,819,810,729}, whose four projective representatives have rank four. Hence no negative-sign automorphism comes from a projective collineation. More generally the positive-sign subgroup acts transitively on the exotic lines: all eight local lines through 0 are rotations of the first under Frobenius, and translations move base points. So every negative-sign automorphism swaps all exotic lines with independent tetrahedra. The 205 subfield lines are intrinsically recognizable, as their edges have only two common neighbors.

## Exactly four ways to choose one four-clique per exotic edge

Form the auxiliary graph on the 3,280 nonsubfield four-cliques. Join two if they share an edge of the original graph. Every exotic edge is in two such cliques, one line and one independent tetrahedron. No two cliques share three points, since every triangle of the original graph lies in a unique K4 (each edge of a local neighborhood is in exactly one local triangle). The auxiliary graph is therefore bipartite and 6-regular, with 9,840 edges. The replay finds **two** connected components of size 1,640 each. Since each shared edge demands that exactly one endpoint be chosen, the choice is one color class per component, giving exactly four coverings of the exotic edges. Translations preserve both components and their colors; Frobenius swaps the components without swapping the geometric types, while inversion swaps the colors inside both components. Thus the two uniform choices and the two mixed choices form distinct automorphism orbits. This is stronger than an unmarked count of K4s: it captures exactly how much geometric marking an edgewise line-cover rule leaves undetermined.

## Exact replay

The inputs are the already verified Cayley table, local cube labels, and projective ranks. The two blocks are independent.

```js
const n=820,S=[1,3,9,10,27,30,81,90,91,205,243,270,273,410,547,550,577,615,729,730,739,790,793,810,811,817,819], C=[[1,9,10,81,90,91,729,730,739,810,811,819],[3,27,30,243,270,273,547,550,577,790,793,817],[205,410,615]], T=[{"degs":[[[1,10,91],2],[[1,730,811],4],[[9,10,739],4],[[9,90,819],2],[[81,90,91],4],[[81,810,811],2],[[729,730,739],2],[[729,810,819],4]],"match":[0,1,2,6,4,5,3,7]},{"degs":[[[3,30,273],2],[[3,550,793],4],[[27,30,577],4],[[27,270,817],2],[[243,270,273],4],[[243,790,793],2],[[547,550,577],2],[[547,790,817],4]],"match":[0,1,2,6,4,5,3,7]}];
const mod=x=>(x%n+n)%n,S0=new Set(S);
const X=[0,...S], id=new Map(X.map((x,i)=>[x,i]));
const dist=new Uint8Array(n).fill(255);dist[0]=0;
const Q=[0];for(let i=0;i<Q.length;i++)for(const x of S){
 const b=mod(Q[i]+x);if(dist[b]===255){Q.push(b);dist[b]=dist[Q[i]]+1;}
}
const sig=(x,A)=>String.fromCharCode(...A.map(a=>48+dist[mod(x-a)]));
const V=Array.from({length:n},(_,i)=>i);
const lookup=new Map();for(let x=0;x<n;x++){const k=sig(x,X);if(!lookup.has(k))lookup.set(k,[]);lookup.get(k).push(x);}
const collisions=[...lookup.values()].filter(a=>a.length>1);
const far=collisions.flat().sort((a,b)=>a-b), farSet=new Set(far), near=V.filter(x=>!farSet.has(x));
const farLook=new Map(far.map(x=>[sig(x,near),x]));
if(farLook.size!==far.length)throw Error('far not separated');
const positions=C.slice(0,2).map((comp,i)=>new Map(comp.map(v=>[v,T[i].degs.flatMap(([tri],j)=>tri.includes(v)?[T[i].match[j]]:[]).sort((a,b)=>a-b)])));
const pairKey=(a,b)=>a<b?a+8*b:b+8*a;
const cubeToV=positions.map(P=>new Map([...P].map(([v,[a,b]])=>[pairKey(a,b),v])));
const perms=[[0,1,2],[0,2,1],[1,0,2],[1,2,0],[2,0,1],[2,1,0]];
const cube=[];for(const p of perms)for(let b=0;b<8;b++)cube.push(Array.from({length:8},(_,a)=>b^(((a>>p[0])&1)+2*((a>>p[1])&1)+4*((a>>p[2])&1))));
const sortedVs=V.filter(x=>!id.has(x)); const survivors=[];
let checkCount=0;
for(let flip=0;flip<2;flip++)for(const f of cube)for(const g of cube)for(const p of perms){
 const A=X.slice();
 for(let i=0;i<2;i++)for(const [v,[a,b]] of positions[i]){
  const h=i?g:f;A[id.get(v)]=cubeToV[i^flip].get(pairKey(h[a],h[b]));
 }
 for(let i=0;i<3;i++)A[id.get(C[2][i])]=C[2][p[i]];
 checkCount++;
 let ok=true;
 for(const x of sortedVs){if(!lookup.has(sig(x,A))){ok=false;break;}}
 if(ok){
  const map=Array(n).fill(-1);
  for(const y of near){const b=lookup.get(sig(y,A));if(!b||b.length!==1){ok=false;break;}map[b[0]]=y;}
  if(!ok||near.some(x=>map[x]<0)){survivors.push([A[id.get(1)],false,false]);continue;}
  const imageNear=near.map(x=>map[x]);
  for(const y of far){const x=farLook.get(sig(y,imageNear));if(x===undefined){ok=false;break;}map[x]=y;}
  const ae=ok&&map.every((y,x)=>y>=0&&S.every(s=>S0.has(mod(map[mod(x+s)]-y))));
  survivors.push([A[id.get(1)],ae,map.every((y,x)=>y===mod(x*A[id.get(1)]))]);
 }
}
const expected=[1,3,9,27,81,91,243,273,547,577,729,739,793,811,817,819];
const units=survivors.map(v=>v[0]).sort((a,b)=>a-b);
if(lookup.size!==813||checkCount!==27648||survivors.some(v=>!v[1]||!v[2])||JSON.stringify(units)!==JSON.stringify(expected))throw Error(JSON.stringify(survivors));
if(!T[0].degs.some(([a,d])=>d===2&&String(a)==="1,10,91")||!T[0].degs.some(([a,d])=>d===4&&String(a)==="729,810,819"))throw Error("inversion witness");
```

```js
const n=820,mod=x=>(x%n+n)%n;
const locals=[[[0,1,10,91],2],[[0,1,730,811],4],[[0,9,10,739],4],[[0,9,90,819],2],[[0,81,90,91],4],[[0,81,810,811],2],[[0,729,730,739],2],[[0,729,810,819],4],[[0,3,30,273],2],[[0,3,550,793],4],[[0,27,30,577],4],[[0,27,270,817],2],[[0,243,270,273],4],[[0,243,790,793],2],[[0,547,550,577],2],[[0,547,790,817],4]];
const K=new Map();for(let a=0;a<n;a++)for(const [t,d] of locals){
 const u=t.map(x=>mod(x+a)).sort((a,b)=>a-b),k=u.join(",");
 if(!K.has(k))K.set(k,[u,d]);
}
const tiles=[...K.values()], E=new Map();
for(const [i,[v,d]] of tiles.entries())for(let a=0;a<4;a++)for(let b=a+1;b<4;b++){const k=v[a]*n+v[b];if(!E.has(k))E.set(k,[]); E.get(k).push([i,d]);}
const N=tiles.map(()=>[]);
for(const arr of E.values()){if(arr.length!==2||arr[0][1]===arr[1][1])throw Error("edge seam");const i=arr[0][0],j=arr[1][0];N[i].push(j);N[j].push(i);}
const todo=new Set(tiles.map((_,i)=>i)),sz=[], comps=Array(tiles.length).fill(-1);
while(todo.size){
 const i=todo.values().next().value,Y=[i];todo.delete(i);
 for(let k=0;k<Y.length;k++)for(const j of N[Y[k]])if(todo.delete(j))Y.push(j);
 for(const j of Y)comps[j]=sz.length;
 sz.push(Y.length);
}
const Kidx=new Map(tiles.map(([u],i)=>[u.join(","),i]));
const key=a=>a.map(mod).sort((x,y)=>x-y).join(",");
const action=[[1,1],[3,0],[-1,0]].map(([a,b])=>{
 const vals=new Map();
 for(let i=0;i<tiles.length;i++){
  const c=comps[i],x=Kidx.get(key(tiles[i][0].map(x=>a*x+b))), d=comps[x], sign=tiles[i][1]!==tiles[x][1];
  const k=(c!==d)+2*sign;vals.set(k,(vals.get(k)??0)+1);
 }
 return [...vals];
});
const data={k:tiles.length,e:E.size,sz,degs:[...new Set(N.map(x=>new Set(x).size))],action};
const expect={k:3280,e:9840,sz:[1640,1640],degs:[6],action:[[[0,3280]],[[1,3280]],[[2,3280]]]};
if(JSON.stringify(data)!==JSON.stringify(expect))throw Error(JSON.stringify(data));
```
