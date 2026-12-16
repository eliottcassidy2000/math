# From pentagon bands to five Petersen pairs: overlap protects, but costs reads

This is an exact geometric analogue of the [hidden-scale bit game](https://github.com/eliottcassidy2000/math/blob/e3346d3d4650a495406b4431989df251f8d3fea3/research/collatz-hidden-scale-adaptive-one-bit-error-exact-budget.md), not a claim that its existing physical Collatz bit positions have Petersen incidence.

Put a hidden token at one vertex of a graph. An edge is a physical yes/no query: is the token on one of its endpoints? No edge can be reread. The answer word for a vertex is its incident-edge vector, so on a queried subgraph H the distance between two vertices is
```
d_H(u)+d_H(v)−2·1_{uv∈E(H)}.
```
Every adjacent pair on a cycle has distance two; no selection of its edge queries can correct one wrong reply. Moving from the degree-two Moore pentagon to the cubic Petersen graph changes the adjacent distance from two to four. This is a literal error-correction transition in the same measurement model, not an identification of dimension with degree.

## The five-pair readout

Draw Petersen as a pentagon, a pentagram, and five spokes joining corresponding positions. Each spoke names a class of two hidden states. Keeping one bit of within-spoke orientation agrees with the Collatz distinction between a pair label and a finer member label; however the target here is the **five-valued spoke label**, not the binary break type. With one wrong reply and no rereads, the exact adaptive edge-read costs are **9 for the spoke label, 10 for the whole vertex**. Both counts come from the finite minimax below.

For the whole vertex, the sharp fixed cost is **12**. A feasible queried subgraph cannot have a vertex of degree zero or one: degree zero forces all other degrees to be three, which is incompatible with deleting its incident edges; degree one gives adjacent distance at most two. Thus deleted edges are a matching. Their endpoints cannot have any remaining edge between them, or that edge would connect two degree-two vertices at distance two. The deleted set is an induced matching. If it has k edges, its 2k endpoints send 4k surviving edges to the other 10−2k vertices, so 4k≤3(10−2k), i.e. k≤3. Three deletions are attained by edges (5,7),(1,6),(3,4) in the notation below. This gives minimum distance at least three, including the nonadjacent pairs.

```js
const E=[];
for(let i=0;i<5;i++)E.push([i,(i+1)%5],[i+5,(i+2)%5+5],[i,i+5]);
const Q=E.map(([i,j])=>(1<<i)|(1<<j)), U=1023;
const classes=Array.from({length:5},(_,i)=>(1<<i)|(1<<(i+5)));
const pop=x=>x.toString(2).replace(/0/g,"").length;
function test(full,h){
 const memo=new Map();
 function win(x,y,A,h){
  const z=x|y;
  if(full ? !(z&(z-1)) : classes.some(b=>(z&b)===z))return true;
  if(!h || (full && (h+1)*pop(x)+pop(y)>2**h))return false;
  const k=[x,y,A,h].join();
  if(memo.has(k))return memo.get(k);
  for(let j=0;j<Q.length;j++)if(A>>j&1){
   const a=Q[j],b=U^a,B=A^(1<<j);
   if(win(x&b,(y&b)|(x&a),B,h-1)&&win(x&a,(y&a)|(x&b),B,h-1)){
    memo.set(k,true);return true;
   }
  }
  memo.set(k,false);return false;
 }
 return win(U,0,(1<<15)-1,h);
}
if(test(false,8)||!test(false,9)||test(true,9)||!test(true,10))
 throw Error('depth');
```

Here x and y are the possible vertices after zero and one lies respectively. Each answer keeps its matching candidates at the same layer and moves contradictory no-lie candidates into the spent layer. The cardinality bound used only for whole-vertex recovery counts distinct possible remaining transcripts. Disabling it gives the same recurrence.

## The literal three-to-five and what it does not say

There is a second, independent exact 3→5 in regular geometry. For a regular face/vertex symbol {p,q}, with p,q≥3, the Euclidean condition 1/p+1/q=1/2 gives (3,6),(4,4),(6,3). The spherical condition >1/2 gives (3,3),(3,4),(4,3),(3,5),(5,3). Duality leaves one item fixed and swaps two pairs in the spherical list. The triangular and hexagonal flat pair becomes the triangle/valence-five and pentagon/valence-three pair; along the q=3 edge, the square and triangle give the cube and tetrahedron. These are Euler-curvature constraints, not properties of the query recurrence. Petersen is not the edge graph of a Platonic solid. Its five spokes and the five spherical symbols are different exact fives.

The useful shared principle is to preserve **which two witnesses overlap**. For the independent physical Collatz bands the overlap data are absent and the costs are 3G fixed and 2G adaptive for G≥3. For a cubic graph the geometric overlap is intentional; the distance formula prices it, and feedback dispenses with some of the fixed-bank edges. This gives a clean model for asking which overlaps could be realized by actual table cells, not a proof that those overlaps exist.

## Fixed spoke-label budget: eleven, not twelve

For the spoke label, only pairs from different spokes need distance three. The exact fixed optimum is checked by the following full 15-position enumeration.

```js
let best=16, minimumBanks=0;
for(let mask=0;mask<1<<15;mask++){
 const k=pop(mask); if(k>best)continue;
 const words=Array(10).fill(0);
 for(let j=0;j<15;j++)if(mask>>j&1){
  const [a,b]=E[j];words[a]|=1<<j;words[b]|=1<<j;
 }
 let ok=true;
 for(let a=0;a<10;a++)for(let b=0;b<a;b++)
  if(a%5!==b%5&&pop(words[a]^words[b])<3)ok=false;
 if(!ok)continue;
 if(k<best){best=k;minimumBanks=0;} minimumBanks++;
}
if(best!==11||minimumBanks!==5)throw Error([best,minimumBanks]);
```
Thus the two read tariffs are 11 fixed versus 9 adaptive for the spoke, and 12 fixed versus 10 adaptive for the full vertex. This is not a comparison with the separate [tetrahedral holonomy](https://github.com/eliottcassidy2000/math/blob/cedf7055d94ffce1c82f723c2e4cc4d769c8962b/research/weil-moore-tetrahedral-five-distinct-holonomy-reads.md) or [cut-check model](https://github.com/eliottcassidy2000/math/blob/3c93901903d0352656f87677585f674bdd05b78c/research/moore-cycle-to-petersen-one-fault-cut-checks.md), which have different legal queries.
