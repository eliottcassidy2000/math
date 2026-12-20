# All 40,320 symmetries of the unsigned Paley(7) torus code act on a hidden octad

Use the [nonincident point–plane dictionary](https://github.com/eliottcassidy2000/math/blob/d9d9e3e9c880a55b1232cf49749b62fd65711e30/research/euclid-paley7-face-code-point-plane-geometry.md) for the [120 unsigned torus words](https://github.com/eliottcassidy2000/math/blob/b6eb1827c8af26ad2c891c7b7813c5429e5de2d1/research/riemann-paley7-unsigned-torus-face-code.md). The full metric group has **exactly** 40,320 elements: the known GL(4,2) plus duality already give all of them. More unexpectedly, **every one** of the 40,320 is induced by a permutation of the 35 face coordinates. There is an eighth, distinguished label that physical seven-vertex relabelings are not allowed to move.

## Metric upper bound without a graph-isomorphism search

Write a word as (x,f) with f(x)=1. The ambient vector space F₂⁴⊕(F₂⁴)* carries the nondegenerate polar pairing B((x,f),(y,g))=f(y)+g(x). From the distance dictionary, B is 1 exactly at distance 18. The words span the ambient space: for any nonzero u choose a nonzero f that vanishes on u, and an x with f(x)=1. Then (u,0)=(x,f)+(x+u,f); the dual argument works on the other summand. Any metric permutation preserves all these pairings and extends uniquely linearly: a relation among words is zero exactly when its pairing with every word is zero. This also proves the extension preserves the quadratic form f(x), since its value on word generators and its polar pairing are fixed.

The metric recovers the two summands, not merely the polar form. Among nonzero singular vectors, exactly those lying wholly in one summand are **never** a sum of two words at distance 24. To see this, sums within one summand come from pairs sharing one coordinate, hence are at distance 12. For a mixed singular vector (u,h) we have u,h≠0 and h(u)=0. Choose x in ker(h) outside ⟨u⟩ and choose f with f(x)=1, f(u)=0. Its two summands (x,f) and (x+u,f+h) are distinct words with both crossed evaluations equal to one; the distance is 24. Therefore the pure summands' union is intrinsic. Addition identifies its two parts, since the sum of points in opposite parts is mixed, not pure. Any metric automorphism preserves or swaps the summands. A preserving one is fully specified by a basis change on the first summand and its inverse dual on the second. Swapping adds exactly a factor of two. This gives the upper bound 2·|GL(4,2)|=40,320, attained by the already known action.

## The hidden eighth label acts on actual code coordinates

Adjoin a label ∞. Identify a face triple A with the unordered 4+4 partition (A∪{∞}) | complement of that block. Each partition has exactly one block containing ∞, so this is a bijection of all 35 face coordinates. Permuting the seven original labels already preserves the code. It suffices to test the transposition (0,∞) since that and the physical S₇ generate every permutation of eight labels. Under this transposition a triple containing 0 stays fixed; otherwise it is replaced by its complement inside {1,…,6}. The replay checks all 120 words and every image is again a word.

The S₈ action on partitions is faithful. If a permutation fixes every partition and takes i to j≠i, it must preserve each block containing i and j as a set, hence it preserves {i,j} and fixes the other six points individually (intersect the blocks having any prescribed one of those six points along with i,j). But swapping i,j alone does not fix a partition that separates them. Thus only identity is in the kernel. Nor can a nonidentity coordinate permutation fix all 120 words: each coordinate has a different membership column, as is verified below. The S₈ coordinate group therefore injects into the metric group and already reaches its upper bound.

So there are three distinct observers:
- Physical labels: S₇ of order 5,040.
- All code-coordinate permutations: S₈ of order 40,320, using the hidden octad.
- All distance permutations: the same 40,320, represented as GL(4,2) with duality.

These extra permutations are not geometric relabelings of a single seven-vertex torus. For instance (0,∞) sends triangle coordinates not containing 0 to complements on the six other vertices. This is a code symmetry, not an assertion about oriented arrows or an enlarged set of physical points.

## Replay

The initial incidence and code enumeration is the pinned point–plane replay above. The final checks test the one extra generator and why the coordinate action on words is faithful.

```js
const T=[];for(let i=0;i<7;i++)for(let j=i+1;j<7;j++)for(let k=j+1;k<7;k++)T.push([i,j,k].join());
const idx=new Map(T.map((x,i)=>[x,i]));
const msk=(a,b,c)=>1n<<BigInt(idx.get([a,b,c].sort((x,y)=>x-y).join()));
const pc=x=>{let n=0;while(x){x&=x-1n;n++;}return n;};
const F=new Set(),V=new Set();
const A=(i,j)=>[1,2,4].includes((j-i+7)%7);
function perms(P,U){
 if(U.length){for(const x of U)perms(P.concat(x),U.filter(y=>x!==y));return;}
 let f=0n,v=0n;
 for(let i=0;i<7;i++)f|=msk(P[i],P[(i+1)%7],P[(i+3)%7]);
 for(let i=0;i<7;i++)for(let j=i+1;j<7;j++)for(let k=j+1;k<7;k++)
  if(A(P[i],P[j])===A(P[j],P[k])&&A(P[j],P[k])===A(P[k],P[i]))v|=msk(i,j,k);
 F.add(f);V.add(v);
}
perms([],[0,1,2,3,4,5,6]);
const L=[...F],G=L.map((x,i)=>L.flatMap((y,j)=>i!==j&&(x&y)===0n?[j]:[]));
const c=Array(30).fill(-1),Q=[0];c[0]=0;
for(let k=0;k<Q.length;k++)for(const j of G[Q[k]]){if(c[j]===c[Q[k]])throw Error("bipartite");if(c[j]===-1){c[j]=1-c[Q[k]];Q.push(j);}}
if(Q.length!==30 || c.filter(x=>!x).length!==15 || G.some(r=>r.length!==8))throw Error("shores");
const M=c.flatMap((x,i)=>x?[]:[G[i].reduce((z,j)=>z|(1n<<BigInt(j)),0n)]);
const MT=c.flatMap((x,i)=>!x?[]:[G[i].reduce((z,j)=>z|(1n<<BigInt(j)),0n)]);
const piv=new Map();for(let x of M)while(x){const j=x.toString(2).length;if(piv.has(j))x^=piv.get(j);else{piv.set(j,x);break;}}
if(piv.size!==4||new Set(M).size!==15||new Set(MT).size!==15||M.includes(0n)||MT.includes(0n))throw Error("linear labels");
const unions=new Set();
for(let i=0;i<30;i++)for(let j=i+1;j<30;j++){
 const n=pc(L[i]&L[j]);
 if(c[i]===c[j]?n!==1:n!==0&&n!==3)throw Error("intersection");
 if(!n){const w=L[i]|L[j];if(unions.has(w))throw Error("not unique");unions.add(w);}
}
if(V.size!==120||unions.size!==120||[...V].some(x=>!unions.has(x)))throw Error("words");
const hidden=T.map(x=>{const a=x.split(",").map(Number);return idx.get(a.includes(0)?x:[1,2,3,4,5,6].filter(z=>!a.includes(z)).join());});
if(new Set(hidden).size!==35 || hidden.some((h,i)=>hidden[h]!==i))throw Error("coordinate involution");
function swapInfinity(w){let y=0n;for(let i=0;i<35;i++)if(w>>BigInt(i)&1n)y|=1n<<BigInt(hidden[i]);return y;}
if([...V].some(w=>!V.has(swapInfinity(w))))throw Error("generator");
const cols=T.map((_,i)=>[...V].map(w=>String(w>>BigInt(i)&1n)).join(""));
if(new Set(cols).size!==35)throw Error("coincident coordinates");
```
