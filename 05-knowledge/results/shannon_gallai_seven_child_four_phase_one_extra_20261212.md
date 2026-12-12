# Four Gallai phases on seven children with one extra read

For seven labeled children in an unknown linear order, given four independently readable ancestor phases, the exact nonadaptive budget is **22 quadrilateral comparisons** in the signed comparison model: all 21 pairs once, plus one extra comparison. One can instead use just the 21 pairs and recover the four phases up to their simultaneous complement, and the linear order up to precisely the corresponding reversal. This extends [the seven-child three-phase bank](https://github.com/eliottcassidy2000/math/commit/8451c44d4df289e53b69fc9dde6e5002b53f94bc); it is not a four-bit zero-extra bank.

Split the complete pair set into these four colored cycles:
\[
\begin{array}{ll}
A:&1-3-2-5-6-1,\\
B:&1-5-3-4-7-1,\\
C:&2-4-6-3-7-2,\\
D:&1-2-6-7-5-4-1.
\end{array}
\]
Use the corresponding ancestor as reference on each color. The cycles have disjoint edge sets and cover all 21 pairs. For each nonempty proper subset of the four colors its union is not a disagreement graph of two total orders. The finite certificate below computes the entire set of disagreement graphs on seven vertices exactly and checks the fourteen unions. The full union is complete, the disagreement graph of an order and its reverse. Thus the only ambiguity is the common flip and simultaneous reversal, which actually leaves the 21 readings fixed. Comparing any one pair once more against the fixed root provides an absolute reference, removing that last ambiguity. An available pure phase probe for any of the four phases works too.

For sharpness, every pair must occur in a correct nonadaptive bank: take two sibling orders differing only at an adjacent pair whose comparison was omitted, with phases fixed. At 21 probes there is therefore exactly one probe per pair. Any non-permutation graph has at least five edges: a connected graph with at most four edges has at most five vertices and is one of the eleven graphs checked below, and disjoint union preserves realizability as a disagreement graph. Each individual phase support must be a non-permutation graph, as must the complement of the union of all phase supports (complementing a disagreement graph is achieved by reversing one order). Four phases plus the uncolored complement would need at least 25 edges, more than 21.

On every affine line of \(\mathbb F_7^r\) this gives four phases with one additional read per line, or the same four relative phases modulo an independent line reference ambiguity. Intersecting lines share at most one vertex, so other lines never change any of the 21 restrictions. If some ancestor phases are already fixed independently, the extra reads are only needed on lines with no fixed phase. This is a finite exact budget, distinct from the asymptotic many-pentagon constructions.

## Replay

```js

function masks(n){
 const E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);
 const O=[];function walk(a,seen){if(a.length===n){const pos=[];a.forEach((v,i)=>pos[v]=i);O.push(E.reduce((s,[u,v],i)=>s+(pos[u]>pos[v]?2**i:0),0));return;}for(let i=0;i<n;i++)if(!(seen>>i&1))walk([...a,i],seen|1<<i);}
 walk([],0);const D=new Uint8Array(2**E.length);
 for(const u of O)for(const v of O)D[u^v]=1;
 return [E,D];
}
const pop=x=>{let c=0;while(x){x&=x-1;c++;}return c;};


const tiny=[
 [1,[]],[2,[[1,2]]],[3,[[1,2],[2,3]]],
 [4,[[1,2],[2,3],[3,4]]],[4,[[1,2],[1,3],[1,4]]],[3,[[1,2],[1,3],[2,3]]],
 [5,[[1,2],[2,3],[3,4],[4,5]]],[5,[[1,2],[1,3],[1,4],[1,5]]],
 [5,[[1,2],[1,3],[1,4],[4,5]]],[4,[[1,2],[2,3],[3,4],[1,4]]],
 [4,[[1,2],[1,3],[2,3],[1,4]]]
];
function mask(E,L){return E.reduce((z,[a,b],i)=>z+((L.some(([u,v])=>u===a+1&&v===b+1)?1:0)*2**i),0);}
for(const [n,L] of tiny){const [E,D]=masks(n);if(!D[mask(E,L)])throw Error("small support");}
const groups=[
 [[1,3],[1,6],[2,3],[2,5],[5,6]],
 [[1,5],[1,7],[3,4],[3,5],[4,7]],
 [[2,4],[2,7],[3,6],[3,7],[4,6]],
 [[1,2],[1,4],[2,6],[4,5],[5,7],[6,7]]
];
const [E,D]=masks(7), colors=groups.map(L=>mask(E,L));
if(colors.reduce((a,b)=>a^b,0)!==D.length-1||groups.reduce((z,L)=>z+L.length,0)!==21)throw Error("bad decomposition");
for(let m=1;m<15;m++){const v=colors.reduce((z,v,i)=>z^((m>>i&1)?v:0),0);if(D[v])throw Error("bad color union");}
console.log("11 connected low-edge cases; 14 seven-child non-permutation unions");
```
