# The maximum-distance graph recovers the entire Paley(7) torus metric

Use the [point–plane coordinates](https://github.com/eliottcassidy2000/math/blob/d9d9e3e9c880a55b1232cf49749b62fd65711e30/research/euclid-paley7-face-code-point-plane-geometry.md) of the 120 unsigned face words: a word is a pair `(x,f)` with `f(x)=1` over F₂⁴. On distinct words, the Hamming distance is 12 if a shore coordinate coincides, and otherwise it is `12+6(f(y)+g(x))`, with the sum taken in the integers.

**Theorem.** Just the distance-24 graph reconstructs every distance. Its full automorphism group is the basis-change group together with duality, of order **40,320**. In particular there are no extra metric symmetries beyond the previously constructed ones. This concerns the unmarked word set, not the torus of one word or its physical vertex labels.

## Recovering the distance

The graph is 21-regular. Two different words at distances 12, 18 and 24 have respectively **6, 3 and 0** common neighbors, as checked directly from the two crossed evaluations in the replay. Thus a distance-blind graph observer can distinguish all three cases by counting common neighbors. A two-step observation suffices even though a single edge/nonedge test collapses 12 and 18.

## Full group bound from five individual marks

Basis changes act by `(x,f) → (Ax,f A⁻¹)`, and a fixed duality swaps the two shores using the standard dot product. These preserve distance and generate a group of order `2·15·14·12·8=40,320`. The action is faithful since all nonzero vectors appear and duality cannot preserve the partition into fixed-x fibers. Basis changes act transitively: extend x to a basis with the other three vectors in ker f.

Fix word 0, then mark words 18, 2, 4, 24 and 1 in the lexicographic bitmask order of the replay. At each stage refine colors by counting graph neighbors in each current color. The numbers of stable cells before the five marks are 4, 18, 31, 48, 72. The marked words' respective cells have sizes 21, 2, 2, 2, 2. After all five marks every cell is a singleton. Since a stabilizer preserves these colors, its next orbit fits inside the marked cell. Consequently the stabilizer of word 0 has size at most `21·2⁴=336`, and the full group has size at most `120·336=40,320`. This is an upper-bound certificate along one refinement path, not a heuristic based on failing to find other symmetries.

The [marked-register index](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/marked-register-cross-topic-index.md) distinguishes data erased from data merely unlabelled. Here the binary relation erases two distance labels but does not erase their recoverability. Conversely the full abstract symmetry order still exceeds the seven-label permutation group order by a factor of eight. This is a finite, exact comparison of symmetry groups under forgetting a register, not a claim about the stages of a group automorphism tower.

## Higher-dimensional extension: the same graph recovers the shores

For dimension d≥5, define the same graph of marked nonincidences, connecting distinct-shore pairs when both cross-evaluations are 1. Put A=2^(d−3). For different words the common-neighbor count is as follows:

| Pair type | Common neighbors |
|---|---:|
| Shared point or shared covector | (2A−1)(2A−2) |
| Distinct shores, zero cross-evaluations equal to 1 | (2A−1)A |
| Distinct shores, one cross-evaluation equal to 1 | (2A−1)(A−1) |
| Distinct shores, two cross-evaluations equal to 1 | (2A−2)(A−2) |

For shared point x, choose z other than x with f(z)=g(z)=1 (2A−1 choices), then choose h(x)=h(z)=1 excluding f and g (2A−2 choices). Shared covector follows by duality. With distinct x,y and f,g, let k be the number of crossed 1s. There are 2A candidates z with f(z)=g(z)=1. Of those, k are x or y and one more is x+y precisely when k=0; x+y cannot satisfy h(z)=h(x)=h(y)=1. Each remaining z has A possible h satisfying those three conditions, of which k are rejected as h=f or g. This also proves the dimension-four common-neighbor counts without the replay.

For d≥5 all four displayed numbers are distinct. In particular the distance-24 graph recovers the relation “shares one coordinate.” Its maximal cliques are the fixed-point and fixed-covector stars: once two words in a clique share a point but not a covector, every other word in that clique must share that same point. The intersections of stars reconstruct the bipartite evaluation graph. This graph is connected (two distinct nonzero points have a common covector evaluating to 1), so a symmetry either preserves both shores or swaps them. For a shore-preserving symmetry (u,v), evaluation invariance forces u(x+y)=u(x)+u(y): extend u by u(0)=0 and test against every covector v(f). Then v is inverse transpose, so the group is exactly GL_d(F₂) extended by duality, now without refinement. Dimension four is the unique d≥4 in which a common-neighbor read cannot distinguish the shared-coordinate pairs from the pairs with no crossed 1s. The seven-vertex torus lands exactly on that collision.

```js
const W=[];
function dot(x,y){let v=0;for(let z=x&y;z;z&=z-1)v^=1;return v;}
for(let x=1;x<16;x++)for(let f=1;f<16;f++)if(dot(x,f))W.push([x,f]);
const n=W.length;
function dist([x,f],[y,g]){
  if(x===y&&f===g)return 0;
  if(x===y||f===g)return 12;
  return 12+6*(dot(x,g)+dot(y,f));
}
const A=W.map(u=>W.map(v=>+(dist(u,v)===24)));
if(A.some(r=>r.reduce((s,a)=>s+a,0)!==21))throw Error("degree");
const common={12:6,18:3,24:0};
for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)
 if(A[i].reduce((s,a,k)=>s+a*A[j][k],0)!==common[dist(W[i],W[j])])throw Error("distance");
let C=Array(n).fill(0); C[0]=1;
function refine(){
 for(;;){
   const k=1+Math.max(...C), ids=new Map();
   const next=A.map((row,i)=>{
     const h=Array(k+1).fill(0);h[0]=C[i];
     row.forEach((a,j)=>h[1+C[j]]+=a);
     const s=h.join(",");if(!ids.has(s))ids.set(s,ids.size);return ids.get(s);
   });
   C=next;if(ids.size===k)return k;
 }
}
const path=[];
for(const i of [18,2,4,24,1]){
 const k=refine(), m=C.filter(c=>c===C[i]).length;
 path.push([k,m]); C[i]=k;
}
if(refine()!==120 || JSON.stringify(path)!=="[[4,21],[18,2],[31,2],[48,2],[72,2]]")throw Error("stabilizer");

```
