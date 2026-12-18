# Nineteen common integral frames cover all 65 minimal Petersen repairs

The [sixty minimal two-edge repairs](https://github.com/eliottcassidy2000/math/blob/60cb076c924d133c84bb183cf173486efb8544f8/research/cauchy-petersen-common-integral-repair-frames.md) require exactly sixteen common straight integer-length drawings; there are [independent finite certificates](https://github.com/eliottcassidy2000/abstract-structures/blob/6a6ac5823c96496e9a26c03b2e929b83e67a6dc8/abstract-concepts/petersen-exact-sixteen-integral-repair-frames.md) and [our exact portfolio](https://github.com/eliottcassidy2000/math/blob/869aae2752451df68c3d3fc8322f0afd3da84f1e/research/cauchy-petersen-sixteen-integral-repair-portfolio.md). Add the [five genuine three-edge repairs](https://github.com/eliottcassidy2000/math/blob/b649aaa66099779a7954438293d84d63f384e8ab/research/hardy-petersen-minimal-planar-deletion-sets-and-reliability.md), and the exact answer becomes **19**. In fact, no drawing can serve both types. A three-edge-only frame can serve at most two genuine triples, and two is attainable with all original edges straight and integral.

## No pair can share a frame with a genuine triple

Keep the vertices and edges in the [five-label atlas](https://github.com/eliottcassidy2000/math/blob/3060d3a180007136fdd99e6074a9027a79b59a36/05-knowledge/results/planar_shadows_petersen_switching_20261116/README.md). A genuine deletion triple consists of the three Petersen edges omitting a given label. Relabel so that it omits 0. The complement is a singly subdivided K₄; its sphere embedding is unique up to reflection (suppress the degree-two ports and use the tetrahedral embedding). In the printed labels the degree-three vertices are 0 through 3 and the six ports are 4 through 9.

Suppose a single frame serves this triple T and a valid pair D. In the plane drawing left by deleting T, also delete the edges in D outside T. That base remains connected: a legal pair cannot remove both halves at one subdivision port, and K₄ remains connected after removing any two edges. Its facial boundary walks are determined by dropping those darts in the tetrahedral rotation. The remaining edges of T outside D must now be insertable simultaneously without crosses, all with their endpoints pinned. Each such edge must choose two corner occurrences of one face. On any connected-base face, cutting the boundary walk at bridges gives the disk boundary with its distinct corner occurrences; any two chords whose occurrences alternate cannot be inserted without crossing. The test enumerates every choice of corners, including repeated vertices on bridged walks. For every one of the 60 valid pairs D, at least one required edge has no eligible face or the choices force an alternating pair. The exact check below is topological, hence already precludes real straight drawings before imposing integer lengths.

This is the paid-rim distinction from [Kintali's preprint](https://hexagonmath.org/2612.03660v1): knowing that two graphs separately admit plane drawings does not supply a shared embedding with the same marked ports. The [archived unit-distance realization spaces](https://github.com/eliottcassidy2000/math/blob/5204d5d3d028404ae531f9964fcd2e51e1ca6c04/05-knowledge/results/hardy_kuratowski_seven_edge_realization_spaces_20261212.md) concern a different constraint, and the [integer-flow exits](https://github.com/eliottcassidy2000/math/blob/e2d995a66342d88d6bd15a1e2916586cd614891a/05-knowledge/results/petersen_kuratowski_flow_triangles_20261128/README.md) cannot discard the marked rotation or restore the missing corner order by flow weights.

## Exactly three more frames

The five genuine triples partition the fifteen original edges. Any crossing involves two edges and thus can meet at most two of these triples. Since the full Petersen graph is nonplanar, no drawing can serve three genuine triples. Three triple-only frames are therefore necessary.

The fixture below serves the triples omitting 0 and 1. Start with a small three-ray star inside a triangle, place the six ports on the radial and outer edges of the subdivided K₄, then put each outer port close to the *next* outer corner. The extra edges cross once each and connect the two omitted-label triples in a matching. The exact coordinate fixture is perturbed off collinearities and is checked by determinants. The three-center rational-distance argument from the earlier proof makes all fifteen original edges straight and integer-length simultaneously without altering the intersections; if desired also clear the crossing coordinates and split lengths. Relabel this fixture three times to cover triple labels `{0,1}, {2,3}, {4,0}`. Add sixteen pair-only frames. Hence the optimum is 19, not 16 and not merely an upper bound. This says nothing about Pollock's number of summands.

## Exact replay

```js
const pairs=n=>Array.from({length:n},(_,i)=>Array.from({length:n-i-1},(_,j)=>[i,i+j+1])).flat();
const V=pairs(5), E=pairs(10).filter(([i,j])=>V[i].every(x=>!V[j].includes(x)));
const orient=(P,i,j,k)=>{let [[a,b],[c,d],[e,f]]=[i,j,k].map(x=>P[x]);return (c-a)*(f-b)-(d-b)*(e-a);};
const legal=(i,j)=>E[i].every(x=>!E[j].includes(x))&&E[i].some(a=>E[j].some(b=>V[a].every(x=>!V[b].includes(x))));
const all=pairs(15).filter(([i,j])=>legal(i,j)).map(e=>e.join(","));

const T=Array.from({length:5},(_,x)=>E.flatMap(([a,b],e)=>V[a].includes(x)||V[b].includes(x)?[]:[e]));
if(new Set(T.flat()).size!==15||T.some(t=>t.length!==3))throw Error("triple partition");
const C=[[0,9,1,6,2,8],[0,8,2,4,3,7],[0,7,3,5,1,9],[1,5,3,4,2,6]];
const R=V.map(()=>new Map());
const edge=(a,b)=>E.findIndex(e=>e.includes(a)&&e.includes(b));
for(const c of C)c.forEach((v,i)=>{const a=c[(i+c.length-1)%c.length],b=c[(i+1)%c.length];
 if(edge(a,v)<0||edge(b,v)<0||T[0].includes(edge(a,v))||T[0].includes(edge(v,b)))throw Error("rim");
 R[v].set(a,b);
});
if(R.reduce((n,r)=>n+r.size,0)!==24)throw Error("base degree");
function faces(P){
 let seen=new Set(), F=[];
 for(let a=0;a<10;a++)for(const b of R[a].keys()){
   if(P.includes(edge(a,b))||seen.has(10*a+b))continue;
   let x=a,y=b,L=[];
   while(!seen.has(10*x+y)){
     L.push(x);seen.add(10*x+y);let z=R[y].get(x);
     while(P.includes(edge(y,z)))z=R[y].get(z);
     [x,y]=[y,z];
   }
   F.push(L);
 }
 return F;
}
function fits(P){
 const F=faces(P),add=T[0].filter(e=>!P.includes(e)).map(e=>E[e]);
 const opts=add.map(([a,b])=>F.flatMap((f,i)=>f.flatMap((x,j)=>x===a?f.flatMap((y,k)=>y===b?[[i,Math.min(j,k),Math.max(j,k)]]:[]):[])));
 const alt=([f,a,b],[g,c,d])=>f===g&&((a<c&&c<b)!==(a<d&&d<b));
 function go(i,Z){return i===opts.length||opts[i].some(v=>Z.every(w=>!alt(v,w))&&go(i+1,[...Z,v]));}
 return go(0,[]);
}
if(all.length!==60||all.some(P=>fits(P.split(",").map(Number))))throw Error("mixed repair");
const W=[[0,0],[150001,1],[-79998,130004],[-69997,-129991],[-79896,127416],[-67795,-128675],[147706,1305],[-13993,-25982],[-15992,26002],[30009,19]];
for(let [i,j] of pairs(10))for(let k=j+1;k<10;k++)if(!orient(W,i,j,k))throw Error("generic");
const X=pairs(15).filter(([i,j])=>{const [a,b]=E[i],[c,d]=E[j];return orient(W,a,b,c)*orient(W,a,b,d)<0&&orient(W,c,d,a)*orient(W,c,d,b)<0;});
if(String(X)!=="5,14,8,12,11,13"||String(T.flatMap((t,i)=>X.every(e=>e.some(x=>t.includes(x)))?[i]:[]))!=="0,1")throw Error("two triples");
```
