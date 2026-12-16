# Six two-bit conflict buckets need eight one-lie XORs, of full rank

**Exact for abstract complete multipartite swap conflicts.** The [five-bucket projective-line construction](https://github.com/eliottcassidy2000/math/blob/9ecdf63560dc0aaad1cbb5dfb10e6d751bbdb01e/research/gilbreath-conflict-graph-odd-cycle-parity-and-projective-spread.md) extends as follows:
```
number of buckets         2–5   6   7–9
clean fixed XORs           4   5    5
fixed XORs, one lie        7   8    9
```
The middle entry eight does **not** arise by appending parity to any five- or seven-dimensional linear compression. Every eight-read solution for six buckets has rank eight. The inputs have only 19 legal states, but all eight read coordinates are jointly independent as linear functions of the unrestricted swap bits.

## Geometry and the sharp read counts

A nonempty independent set meets only one bucket. The linear images of its two basis indicators generate a binary plane. The decoding alphabet consists of 0 and the three nonzero vectors in every plane. Clean recovery means the planes intersect only at 0; correcting one lie means any two alphabet words have Hamming distance at least three, including from 0.

The clean capacity of m coordinates, for m≥2, is (2^m−1)/3 for m even and (2^m−5)/3 for m odd. The even upper bound counts nonzero vectors. For odd m, the number of holes is 1 mod 3 but cannot be one: the XOR of all binary vectors (and separately of every plane) is zero. For the construction write the ambient space as F₂²×F_(2^(m−2)) when m≥4, embed F₂² linearly into the field, and take the graphs of multiplication by every field element on that embedded subspace. They partition the points with nonzero first coordinate; recurse on the zero-first-coordinate subspace. The bases m=2,3 each have one plane. This is the binary partial line spread construction; see also [Honold–Kiermaier–Kurz, Corollary 1](https://epub.uni-bayreuth.de/id/eprint/3244/3/partial_spreads_and_vsp_rev_arxiv.pdf).

For six buckets use the following pairs of generating columns in eight coordinates, interpreted as little-endian bit masks:
```
(15,51) (86,154) (165,38) (105,25) (209,69) (226,74).
```
The 19-word decoding alphabet has distance three. Seven coordinates cannot work since the 19 disjoint radius-one balls would contain 19·8>128 words. For seven or more buckets, eight coordinates cannot work by [Best–Brouwer–MacWilliams–Odlyzko–Sloane](https://neilsloane.com/doc/Me54.pdf): parity extension gives A(8,3)=A(9,4)=20, but seven buckets need 22 words. Nine coordinates suffice for up to nine buckets by a five-dimensional partial spread followed by a shortened Hamming encoder (nine distinct nonzero parity-check columns spanning F₂⁴, giving a five-dimensional code). Up to five buckets, any two buckets require a dimension-four distance-three alphabet, so the sphere bound and the [7,4,3] Hamming code give seven.

## Why the eight-read bank has full rank

Extend each eight-bit word by its parity bit. This is a linear bijection onto the even subspace in nine coordinates. Its alphabet now has minimum distance at least four. A proper span there lies in a further hyperplane having a parity check with support size 1, 2, 3 or 4, up to a permutation and addition of the all-ones check. Search all these cases as follows.

Enumerate the 6,769 planes whose three even nonzero vectors have weight at least four, and connect two planes iff every one of their nine cross-distances is at least four. A six-bucket bank is a 6-clique. In each hyperplane, fix one plane up to permutations of check coordinates and of their complement. A basis of a plane labels each coordinate by one of 00,01,10,11. Within each coordinate part the three nonzero-type counts, up to a *simultaneous* permutation of the types, determine its orbit; the zero counts follow from the part sizes. The three weights determine those counts since each weight omits exactly one nonzero type. There are 4, 10, 11 and 15 plane orbits in the four hyperplanes; none extends to a 6-clique. The same search with no extra check shows every length-eight optimum has all 18 nonzero words of weight four after extension.

This is complementary to the [Pascal physical fault metric](https://github.com/eliottcassidy2000/math/blob/3a81fe624f4ea2ccc5123d1f9b430a5490659bc9/research/ramanujan-gilbreath-aligned-pascal-mixed-erasure-distance.md): a clean quotient controls the number of independent directions, but may give unnecessarily expensive noisy reads. No tape is asserted to realize this conflict graph.

## Replay

The greedy coloring prunes a clique search only when the remaining candidates, or an initial segment in color order, use too few colors. All edges are defined by physical distances before coloring.

```js
const wt=new Uint8Array(512);for(let i=1;i<512;i++)wt[i]=wt[i>>1]+(i&1);
const good=x=>wt[x]>=4&&!(wt[x]&1);
const L=[];
for(let a=1;a<512;a++)if(good(a))for(let b=a+1;b<512;b++){let c=a^b;if(c>b&&good(b)&&good(c))L.push([a,b,c]);}
function compat(X,Y){for(const x of X)for(const y of Y)if(!good(x^y))return false;return true;}
function key(P){let T=wt[P[0]]+wt[P[1]]+wt[P[2]];return P.map(x=>T/2-wt[x]).sort((a,b)=>a-b).join();}
const canon=new Map();
for(let p of L)if(!canon.has(key(p)))canon.set(key(p),p);

function pack(P,target,bank=L){
 const V=bank.filter(s=>compat(s,P)), n=V.length;
 const adj=Array.from({length:n},()=>new Uint8Array(n));let ee=0;
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(compat(V[i],V[j])){adj[i][j]=adj[j][i]=1;ee++;}
 let nodes=0;
 function color(xs){
   let C=[];for(const v of xs){
    let k=0;for(;k<C.length;k++)if(C[k].every(u=>!adj[u][v]))break;
    if(k===C.length)C.push([]);C[k].push(v);
   } return C;
 }
 function go(xs,k){
  nodes++;
  if(k===0)return [];
  if(xs.length<k)return null;
  const C=color(xs);if(C.length<k)return null;
  const Y=C.flat(),bounds=C.flatMap((r,i)=>r.map(()=>i+1));
  for(let i=Y.length-1;i>=0;i--){
   if(bounds[i]<k||i+1<k)break;
   let v=Y[i],p=go(Y.slice(0,i).filter(u=>adj[u][v]),k-1);
   if(p!==null)return [...p,v];
  }
  return null;
 }
 const G=Array.from({length:n},(_,i)=>i);
 let p=go(G,target-1);
 return [p&&[P,...p.map(i=>V[i])],n,ee,nodes];
}

function splitkey(P,H){
 const z=P.map(x=>[wt[x&H],wt[x&(511^H)]]);
 const p=[0,1,2].sort((i,j)=>z[i][0]-z[j][0]||z[i][1]-z[j][1]);
 return p.map(i=>z[i].join(":")).join(",");
}
let report=[];
for(let weight=1;weight<=4;weight++){
 const H=(1<<weight)-1,B=L.filter(p=>p.every(x=>!(wt[x&H]&1))), roots=new Map();
 for(let p of B){const k=splitkey(p,H);if(!roots.has(k))roots.set(k,p);}
 let nodes=0,witness=null;
 for(let p of roots.values()){
  const z=pack(p,6,B);nodes+=z[3];if(z[0]){witness=z[0];break;}
 }
 report.push([weight,B.length,roots.size,nodes,witness]);
}

const W=[[15,51],[86,154],[165,294],[105,281],[209,325],[226,330]].map(([a,b])=>[a,b,a^b]);
for(let i=0;i<W.length;i++){
 if(W[i].some(x=>wt[x]!==4))throw Error("witness weight");
 for(let j=0;j<i;j++)if(!compat(W[i],W[j]))throw Error("witness distance");
}
if(report.map(x=>x.slice(0,4).join()).join(";")!=="1,1225,4,4;2,1477,10,62;3,1665,11,1874;4,1765,15,37105"||
 report.some(x=>x[4]))throw Error("rank certificate");
for(const [k,p] of canon)if(k!=="2,2,2"&&pack(p,6)[0])throw Error("a nonconstant-weight bucket survived");
```
