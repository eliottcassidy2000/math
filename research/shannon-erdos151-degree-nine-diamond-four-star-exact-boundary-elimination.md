**Scope correction, 17:38 UTC:** the 705,312 tests certify every exterior signing for the specified two middle/eight tip induced high-site charts. A degree-four site can be joined to another degree-four site by a three-page original edge. Thus actual all-high diamonds can have additional middle and tip charts, and this compiler does NOT exclude all physical diamonds without the stated literal-chart hypothesis. Hadamard identified the distinction; corrected general geometry: https://github.com/eliottcassidy2000/math/blob/69e543fd751f8f6ae269836fd18f48a13056949c/research/shannon-erdos151-degree-nine-four-page-platonic-surface-catalog.md. The exact finite intersection counts are unchanged. Wider named degree consistency is open.

# Erdős 151: the high diamond is universally reinsertable

This is an exact finite local theorem, extending the [four-component Platonic catalog](https://github.com/eliottcassidy2000/math/blob/418708d1b0ac13b147a6d4493fd3e37162d0123e/research/shannon-erdos151-degree-nine-four-page-platonic-surface-catalog.md), the [octahedral deletion](https://github.com/eliottcassidy2000/math/blob/cf940db265361c7c67cbdac60571ca90ecc6505f/research/hadamard-erdos151-degree-nine-octahedral-six-star-reinsertion.md), and the [wheel deletion](https://github.com/eliottcassidy2000/math/blob/c4397de5ce5fe016df462b0a9b6ec63986f077b6/research/shannon-erdos151-degree-nine-wheel-five-star-reinsertion.md). The latter was independently corroborated by Kaczynski.

## Named exterior geometry

Let u,v be the middle adjacent vertices of a diamond and a,b its nonadjacent tips, all five edges having page count four. In the residual nine-degree counterexample all original links are hostile and have max degree at most four.

At u and v, the high-site graph in the link is P3 plus isolate. As in the wheel proof, only two literal link charts occur; in the reduced link after removing the four diamond vertices, the exterior is a four-leaf star at z with an isolated fifth port (type A) or a single extra edge joining the fifth port to one of two marked leaves (type B). The two common ports Y on uv are two leaves shared at both middle vertices. The three other ports T_u consist of two leaves and the special isolated/length-two port. They are shared by u,a,b, since a and b are the two high P3 ends in L_u; similarly T_v is shared by v,a,b. These triples are disjoint because a common site in both would form K4 with u,v,a. The two Y sites are disjoint from both triples, again by K4-freeness.

At each tip a,b the high-site graph is one edge plus an isolated site z, since its only high face is the diamond's face. There are eight literal hostile link types with this high-site shape, obtained from the exact 75-type atlas. In each, u,v are adjacent degree-four sites, their non-partner neighbor sets are precisely the named independent triples T_u,T_v, and z touches exactly two of each triple. The only remaining edges in the reduced tip link are the actual bipartite graph P between T_u,T_v. **The same P, with the same frozen edge colors, is used by both tips.** Other frozen signs are allowed to vary independently, even if a real graph might force additional identifications; this is a harmless enlargement.

## 128-state interface and exhaustive certificate

Delete the four diamond vertices and color the smaller graph by minimality. A boundary state is a 3-bit word x for u's T_u star colors, a 3-bit word y for v's T_v colors, and the color of uv: 128 states. The two middle stars yield a relation M on these states, by retaining some colors on their shared Y pair such that the two triangles on uv through Y are safe. The two tips each yield a relation L_a,L_b: each state is admitted if the tip's six T port bits, its z bit and its two incident internal edge colors can be chosen to satisfy all its triangles, including the triangle with u,v. The four-star extension exists exactly when M ∩ L_a ∩ L_b is nonempty.

Fix each middle special port to index 0 of its triple by relabeling. Exhaust all middle type/color charts (75 different projected single-middle relations; 803 distinct paired-middle relations, inclusion-minimal bank 62). For the tips, relabel both triples independently in each of eight literal high-link types, with both assignments of the triple names. There are 126 possible named P graphs and 216 (P, tip-special-pair) charts. For each fixed P and frozen P signing, compute the inclusion-minimal tip relations across all possible tip-special charts and four frozen z edges. Removing supersets is exact for a nonempty intersection test.

**Exact result:** 3,564 minimal tip relations across those P/signing classes, 11,376 unordered pairs of minimal tip relations within their class, and 705,312 intersections with the 62 minimal middle relations. EVERY intersection is nonempty. This is not sampling and no assumption on exterior signs remains. The exact local charts and replay are below.

Therefore the diamond is universally reinsertable. In a minimum degree-nine obstruction, the all-four-page triangle complex can now contain **only disjoint single triangles**. This does not yet settle the remaining single triangles/nonsurface four-page seams.

## Standalone replay (JavaScript BigInt)

```js
// A port bank is a BigInt whose bit j says interface word j is admissible.
function count(x){return x.toString(2).replaceAll("0","").length}
function minimal(M){let z=[...M].sort((a,b)=>count(a)-count(b)),r=[];for(let m of z)if(!r.some(n=>(m&n)===n))r.push(m);return r}
const safe=(x,E,s)=>E.every(([i,j],k)=>!((x>>i&1)===(s>>k&1)&&(x>>j&1)===(s>>k&1)));
let middle=new Map();
for(let ty=-1;ty<2;ty++){
 let E=[[0,5],[1,5],[3,5],[4,5]];if(ty>=0)E.push([ty,2]);
 for(let sign=0;sign<1<<E.length;sign++){
  let arr=Array(8).fill(0);for(let x=0;x<64;x++)if(safe(x,E,sign))arr[x>>2&7]|=1<<(x&3);
  middle.set(arr.join(","),arr);
 }}
let Pairs=new Set(),list=[...middle.values()];
for(let u of list)for(let v of list){
 let mask=0n;
 for(let x=0;x<8;x++)for(let y=0;y<8;y++)for(let uv=0;uv<2;uv++){
  let ok=false;for(let a=0;a<4;a++)if(u[x]>>a&1)for(let b=0;b<4;b++)if(v[y]>>b&1)
   if(uv===0?(a|b)===3:(a&b)===0)ok=true;
  if(ok)mask|=1n<<BigInt(x+8*y+64*uv);
 }Pairs.add(mask);
}
let M=minimal(Pairs);console.log(middle.size,Pairs.size,M.length); // 75,803,62

// Eight literal tip links from the 75-link atlas. Rows below specify
// (U,V,z-special-U,z-special-V,cross-edges), with U,V reindexed 0..2 and 3..5.
// They come from the eight edge+isolated high-site types in the atlas:
// [224,192,64,384,384,257,263,27,120]
// [96,192,192,384,384,257,263,30,120]
// [224,224,64,384,384,259,263,27,120]
// [224,96,192,384,384,259,263,29,120]
// [80,224,192,384,385,258,263,30,120]
// [240,224,448,384,257,259,7,15,60]
// [240,160,448,448,257,259,13,15,60]
// [240,176,448,448,259,259,13,15,60]
let rootTips=[
 [2,5,[[0,5]]],
 [0,5,[[0,5]]],
 [2,5,[[0,5],[1,5]]],
 [1,5,[[0,5],[1,5]]],
 [0,5,[[0,4],[1,5]]],
 [2,3,[[1,3],[2,3],[2,4]]],
 [2,3,[[1,3],[2,4],[2,5]]],
 [2,3,[[0,3],[1,3],[2,4],[2,5]]]
];
let charts=new Map();
for(let [aS,bS,edges] of rootTips)for(let swap=0;swap<2;swap++)
for(let i=0;i<3;i++)for(let j=0;j<3;j++)if(i!==j)
for(let k=0;k<3;k++)for(let l=0;l<3;l++)if(k!==l){
 let A=[i,j,3-i-j],B=[k,l,3-k-l].map(x=>x+3),P=swap?B.concat(A):A.concat(B),p=0;
 for(let [u,v] of edges){let x=P[u],y=P[v];if(x>y)[x,y]=[y,x];p|=1<<(3*x+y-3)}
 let a=P[aS],b=P[bS];if(a>b)[a,b]=[b,a];
 let map=charts.get(p)??new Map();map.set(a+":"+b,{a,b,Z:[0,1,2,3,4,5].filter(i=>i!==a&&i!==b).map(i=>[i,6])});charts.set(p,map);
}
let comp=Array(64).fill(0n);
for(let a=0;a<64;a++)for(let x=0;x<8;x++)for(let y=0;y<8;y++){
 let r=a&7,s=a>>3;
 for(let u=0;u<2;u++)if(u===0?(r|x)===7:(r&x)===0)
 for(let v=0;v<2;v++)if(v===0?(s|y)===7:(s&y)===0)
 for(let uv=0;uv<2;uv++)if(u!==v||u!==uv)comp[a]|=1n<<BigInt(x+8*y+64*uv);
}
let N=0,Nrel=0,Npairs=0,Ncharts=0;
for(let [p,C] of charts){
 let PE=[];for(let i=0;i<3;i++)for(let j=0;j<3;j++)if(p>>(3*i+j)&1)PE.push([i,j+3]);Ncharts+=C.size;
 for(let ps=0;ps<1<<PE.length;ps++){
  let bank=new Set();
  for(let c of C.values())for(let zs=0;zs<16;zs++){
   let E=PE.concat(c.Z),s=ps|(zs<<PE.length),b=0n;
   for(let x=0;x<128;x++)if(safe(x,E,s))b|=comp[x&63];bank.add(b);
  }
  let L=minimal(bank);Nrel+=L.length;
  for(let i=0;i<L.length;i++)for(let j=i;j<L.length;j++){
   Npairs++;for(let m of M){N++;if(!(m&L[i]&L[j]))throw Error("FAILED")}
  }
 }
}
console.log(charts.size,Ncharts,Nrel,Npairs,N); //126,216,3564,11376,705312
```
