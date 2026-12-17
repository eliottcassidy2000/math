# High-residue Mondrian identification: 24 fixed versus 16 adaptive with one wrong tile

Fix the labeled 24-piece certificate, its box and its contact diagram. An observation of a tile reports the two side lengths modulo their specified moduli; a whole report may be erased or wrong. We certify the original layout against all other positive integer layouts respecting the specified diagram, with **no area cap and no equal-area requirement for alternatives**.

The moduli must make the full authentic residue word rigid. Examples are 8192 on both full sides, where [short directed paths pin the coordinates](https://github.com/eliottcassidy2000/math/blob/a51436fece2db010eafc3072b447c4389ba801a9/research/mondrian-24-authentic-coordinate-bits-sharp-area-stability.md), and the sharp [full-side common modulus 3300](https://github.com/eliottcassidy2000/math/blob/8eb22a8627f8520a480d04f16e6871eb0e5203bf/research/mondrian-24-sharp-congruence-stability-all-scales-and-free-boundary-veto.md) when the full named adjacency list is required. The same calculation applies to width and half-height whenever the full authentic word locks that model; replace a one-unit vertical witness by two units in full-height coordinates.

| Fault model | Fixed | Adaptive |
|---|---:|---:|
| Clean | 12 (21,504 optimal banks) | 12 |
| One marked erasure | 15 (14 optimal banks) | 13 |
| One arbitrary wrong tile report | 24 (unique) | 16 |

## Why cuts characterize the observation

In each undirected contact graph, vertices are named segment coordinates, edges are tile sides, and the two pinned outer terminals are identified. A rival assignment gives a residue difference at each vertex, with zero at the root. If either assignment is nonzero, the edge support contains the cut of some nonzero residue class on that axis. If both assignments are zero, the full report agrees, and the assumed rigidity proves the layout authentic. Conversely **every rooted cut** is the exact report support of a genuine rival: shift all coordinates of its nonroot shore by one on that axis. The gaps in the published coordinate lists are greater than two, so every strict order and equality is preserved. This perturbation retains every labeled contact, including those that depend on interval ordering rather than merely sharing a coordinate. This proof works over composite moduli; it uses equality of residues, not field rank. Each modulus must be at least two.

Therefore a fixed bank must meet every cut of both axes in at least 1, 2 or 3 edges, respectively. It is enough to use the inclusion-minimal cuts, or bonds. For clean reads a bank must span the two rooted graphic matroids; 12 is forced by width rank alone. There are 15 three-element minimal supports and their union is all 24 labels, so every tile is mandatory for one wrong report. This tests the same *type* of cut as the [bounded-area exact-side result](https://github.com/eliottcassidy2000/math/blob/6f659512e4fc5a44f1088f74d6f04a55b87a15bf/research/mondrian-geometric-read-budgets-by-two-cut-graphs.md) but with different admissibility: no edge contraction by area cap. It also differs from a [21-label directed proof certificate](https://github.com/eliottcassidy2000/math/blob/f87c3e309e045c98c3b1a4befa0bb385cb0200ad/research/fermat-mondrian-24-shortest-dirichlet-pinning-banks.md), which selects short inequalities *after* the congruence classes have been established. The full congruence rigidity here still depends on the geometric theorem.

## Feedback

For an erasure, query the 12-bank {1,3,5,7,9,10,11,14,15,17,19,20}. If one read is lost, a single substitute for each loss, in that order, is 2,4,6,8,12,18,13,22,16,21,23,24. The substitute reconnects both axes at once if both need repair. A first-query erasure leaves at least 12 clean reads necessary.

For one wrong report, follow the ordered 15-bank in the replay while the answers agree with the original. Its all-agree path has two reads in every cut, as is necessary: a rival crossing only one read could have returned the authentic transcript with one error. If tile t disagrees, choose **one** side on which it disagrees, of axis j, and continue using the additions in the table for that (t,j). If there is a second disagreement, reject the authentic layout. If all subsequent reports agree, let Q be all matching reads. The checks are:
1. Q spans both axes. This excludes any rival for which t was the faulty read.
2. Every cut containing t in axis j meets Q at least twice. This excludes any rival agreeing with t and spending its allowed error somewhere in Q. Indeed a vertex residue level set separates the endpoints of t when the report is genuine and its indicated side disagrees. It contains a bond crossing those endpoints and hence containing t. For this assertion, contract the components on both sides of the cut and take a spanning tree of the resulting connected quotient that includes t. The partition from removing t in that tree lifts to the required bond.

The replay verifies a strategy of at most 16 reads. For the matching lower bound, a 15-read strategy must end its all-agree path at one of the fourteen two-hit banks. Every possible final tile t in any of them belongs to a bond of one axis met exactly twice by the bank. Make the first 14 replies authentic and change at t the indicated side by the signed unit given by the shore-shift witness. The authentic layout needs its one error at t; the cut rival needs its one error at the other read in that bond. The two transcripts coincide. This argument does not presume that feedback is used only on erasures or that the value of a wrong symbol is known before choosing a query.

## Archive mechanism

In [Brooks–Smith–Stone–Tutte, §1.2](https://carlo-hamalainen.net/stuff/Brooks%2C%20Smith%2C%20Stone%20%26%20Tutte%20-%20The%20dissection%20of%20rectangles%20into%20squares%20%281940%29.pdf), the side current is both a relative cycle at the poles and a cocycle around circuits (for square tiles). Here each axis is a gradient graph for its own lengths, and the same tile label ties the two reads together. The [marked tournament reachability archive](https://github.com/eliottcassidy2000/abstract-structures/blob/main/marked-tournament-projection/reachability-star-and-cut-geodesics.md) similarly requires witness edges to hit surviving cuts, but there the cuts are intervals along the Hamilton spine. The literal transfer is the cut-hitting test; the directed reachability preorder and Mondrian geometry are not the same object. The next comparable Gilbreath question is whether local sign/guard reports can admit small *actual* prime-block perturbations on both sides of a cut, rather than only synthetic residue witnesses.

## Replay (JS)

Coordinate table transcribed from the [published certificate](https://github.com/FreemanSlaughter/perfect-mondrian-rectangle/blob/main/construction/rectangular24_coordinates.csv). Enumeration marks forbidden omitted sets and all their supersets. The branch table is a witness, not needed for the lower-bound enumeration.

```js
const T=[[1,0,0,768,11550],[2,768,0,1280,6930],[3,2048,0,14080,630],[4,2048,630,1408,6300],[5,3456,630,12672,700],[6,3456,1330,1584,5600],[7,5040,1330,11088,800],[8,5040,2130,1848,4800],[9,6888,2130,7700,1152],[10,14588,2130,1540,5760],[11,6888,3282,5775,1536],[12,12663,3282,1925,4608],[13,6888,4818,4200,2112],[14,11088,4818,1575,5632],[15,768,6930,1920,4620],[16,2688,6930,6720,1320],[17,9408,6930,1680,5280],[18,12663,7890,3465,2560],[19,2688,8250,2688,3300],[20,5376,8250,1792,4950],[21,7168,8250,2240,3960],[22,11088,10450,5040,1760],[23,0,11550,5376,1650],[24,7168,12210,8960,990]];
const V=T.map(([,x,,w])=>[x,x+w]),H=T.map(([,,y,,h])=>[y,y+h]),all=(1<<24)-1;
const pc=n=>{n-=((n>>>1)&0x55555555);n=(n&0x33333333)+((n>>>2)&0x33333333);return (((n+(n>>>4))&0xf0f0f0f)*0x1010101)>>>24;};
function cutMasks(G,L){const P=new Map([...new Set(G.flat())].filter(x=>x&&x!==L).map((x,i)=>[x,1<<i])),out=new Set();
  for(let s=1;s<(1<<P.size);s++){let m=0;G.forEach(([a,b],i)=>{if(Boolean(s&(P.get(a)??0))!==Boolean(s&(P.get(b)??0)))m|=1<<i;});out.add(m);}return [...out];}
const ids=m=>T.filter((_,i)=>m>>i&1).map(t=>t[0]); 
function minMasks(C){const keep=[];for(const a of [...new Set(C)].sort((a,b)=>pc(a)-pc(b)))if(!keep.some(b=>(a&b)===b))keep.push(a);return keep;}
const xy=minMasks([...cutMasks(V,16128),...cutMasks(H,13200)]);
function fast(Cs,k){
 if(Cs.some(m=>pc(m)<k))return null;
 const prohib=new Set();
 function sub(m,l){if(!l){prohib.add(m);return;}for(let u=m;u;u&=u-1)sub(m^(u&-u),l-1);}
 for(const m of Cs)sub(m,k-1);
 const pp=minMasks([...prohib]), singles=pp.filter(m=>pc(m)===1).reduce((a,b)=>a|b,0), allowed=all^singles, arr=new Uint8Array(1<<24);
 for(const m of pp){if(m&singles)continue;let S=allowed^m;for(let q=S;;q=(q-1)&S){arr[m|q]=1;if(!q)break;}}
 let p=-1,bank=[];for(let q=allowed;;q=(q-1)&allowed){if(!arr[q]){let c=pc(q);if(c>=p){if(c>p){bank=[];p=c;}bank.push(all^q);}}if(!q)break;}
 return {size:24-p,count:bank.length,example:ids(bank[0]),masks:bank};
}

const mask=L=>L.reduce((a,i)=>a|(1<<(i-1)),0);
const axis=[minMasks(cutMasks(V,16128)),minMasks(cutMasks(H,13200))];
const opt=[1,2,3].map(k=>fast(xy,k));
if(JSON.stringify(opt.map(x=>[x.size,x.count]))!=="[[12,21504],[15,14],[24,1]]")throw Error("fixed census");
const shoreMin=xy.filter(m=>pc(m)===3);
if(shoreMin.length!==15||shoreMin.reduce((a,b)=>a|b,0)!==all)throw Error("triple cuts");
const E=[1,3,5,7,9,10,11,14,15,17,19,20],R=[2,4,6,8,12,18,13,22,16,21,23,24];
for(let i=0;i<E.length;i++)if(xy.some(m=>!(m&mask(E.filter((_,j)=>i!==j).concat(R[i])))))throw Error("erasure branch");
for(const B of opt[1].masks)for(const t of ids(B))if(axis.every(C=>!C.some(m=>(m&mask([t]))&&pc(B&m)===2)))throw Error("15-read lower bound");
const order=[[21,[[2,4,6,7,9,10,11,14,15,16,17,19,20,24],[1,2,4,6,7,9,10,11,14,15,16,17,19,20,22]]],[20,[[2,4,6,7,9,10,11,14,15,16,19,23,24],[1,2,4,6,7,9,10,11,14,15,16,19]]],[19,[[1,2,4,6,7,9,10,11,14,15,16,23],[1,2,4,6,7,9,10,11,14,15,16]]],[18,[[1,2,4,6,8,9,10,11,12,14,15],[1,2,4,5,7,9,10,11,12,14,15,22]]],[17,[[1,2,4,6,9,11,13,15,16,22,23],[1,2,4,6,7,9,10,11,15,22]]],[15,[[1,2,3,5,7,9,11,14,16,23],[1,2,4,6,7,9,10,11,13]]],[14,[[1,2,4,6,9,10,11,13],[2,4,6,9,10,11,13,22]]],[11,[[2,4,5,6,8,9,10],[2,4,5,7,9,12,13]]],[10,[[2,4,6,7,9,12],[2,4,6,7,9,12,13]]],[9,[[2,4,5,6,8,12],[2,4,5,7,12,13]]],[7,[[2,4,6,8],[3,5,6,8,13]]],[5,[[2,4,6],[3,4,6,8]]],[4,[[2,3,6],[3,6]]],[2,[[1,3],[1]]],[8,[[6],[13]]]];
let Q=0;
for(const [t,branches] of order){
 for(let j=0;j<2;j++){
  const G=Q|mask(branches[j]),T=mask([t]);
  if((G&T)||pc(G)>15||xy.some(m=>!(G&m))||axis[j].some(m=>(m&T)&&pc(m&G)<2))throw Error("wrong-read branch");
 }
 Q|=mask([t]);
}
if(pc(Q)!==15||xy.some(m=>pc(m&Q)<2))throw Error("all-agree path");
```
