# Exact Gilbreath language splits beyond single-vertex seams

Extend the [dynamic wheel language factorization](./gilbreath-single-vertex-language-cut-exact-dynamic-factorization.md) and the [threshold overlap tensor](./nemenyi-gilbreath-overlap-forest-arithmetic-tensor-smith.md). This is a Boolean tensor splitting test: unlike numerical low rank or matching of marginals, it decides whether *every* left label word can be recombined with *every* right label word. It does not assume the remaining wheel language at any given prime cutoff is a product.

## Cut masks and a minimal exact test

Use a trim finite layered NFA, with a unique source and sink. At any cut let S(u) be the vertices reached by reading a possible prefix u, and T(v) the vertices from which a possible suffix v reaches the sink. Trimming means these nonempty masks correspond exactly to prefixes and suffixes occurring in accepted words. Their combined word is legal precisely when S(u) intersects T(v). Thus the cut splits precisely when the inclusion-minimal attainable S masks all intersect the inclusion-minimal attainable T masks. All larger masks contain a minimum, so their products need not be tested. When the cut passes, retain the two true projection languages; one can make every cut vertex accepting on the left and identify their outgoing transitions into a common source on the right. The projections' concatenation is then exact.

The first useful case not seen by a one-vertex or structural signature test is width three. Assign the prefix labels the vertex masks {0,1}, {0,2}, {1,2}, and assign the suffix labels the same three masks. Every pair intersects, so the relation is the full three-by-three rectangle. But none of the vertices alone covers every word and no two vertices have the same incoming or outgoing language. This is the three pairwise overlaps of a triangle producing a full Boolean product without a common hub.

## How to compute the antichains without determinizing every mask

As prefixes are read, retain pairs (U,i) where U is the full reachable mask for some word and i is a vertex in U reached by one chosen path. Group by i and, for each group, retain only inclusion-minimal U. For every edge i --a--> j, replace (U,i) by (F_a(U),j), where F_a is the full label-a successor map, then prune within each new j. Starting state is (source singleton,source). Reverse the graph for the suffix antichain.

The anchor condition is essential to the proof. If U⊆V and both are anchored at i, then F_a(U)⊆F_a(V) and both contain any j reached by that fixed edge. In contrast, unanchored pruning can erase the only word that survives a future label: two masks {0}⊆{0,1} do not license dropping {0,1} if the next label is enabled only at 1. By induction every attainable anchored mask contains a retained mask at the same vertex: follow an actual path, transfer each edge from the retained smaller mask, and at the next layer use its own minimal representative. Every retained mask comes from a real word. Removing anchors and minimizing once more therefore gives the exact global inclusion-minimal family.

For separation, use k binary labels in sequence, with vertex 0 always retained, bit 1 at step i spawning vertex i, and all spawned vertices persisting under both labels. There are exactly 2^k full reachable masks at the final layer, but at any layer the masked records reduce to the singleton anchor {0} and one {0,i} per spawned i. k=16 gives 65,536 full masks and only 17 anchored records. This family shows a possible saving, not a polynomial upper bound. It can be trimmed by connecting all cut vertices to a common terminal next label.

## Replay and scope

The standalone replay compares exact subset determinization to the anchored antichains on 8,000 layered cuts, checks the strict triangle example, and checks the 16-label separation. The arbitrary random graphs are used to audit mask propagation (trimming is required before using masks to certify a split of an accepted language). No lower sieve cutoff is claimed. The next arithmetic test is to invoke the method only after structural splitting fails, measure the widths of the residual cuts it opens, and check the two-anchor tape again.

```js
// Graph is an array of layers of edges [source, label, destination].
// Widths in this replay are <31, so bitwise masks suffice.
const bit=i=>1<<i;
function exact(es){
 let S=new Set([1]);
 for(const E of es){
  let T=new Set;
  for(const U of S){let m=new Map;
    for(const [i,a,j] of E)if(U&bit(i))m.set(a,(m.get(a)||0)|bit(j));
    for(const V of m.values())T.add(V);
  }
  S=T;
 }return [...S];
}
function minimal(S){return S.filter(U=>!S.some(V=>V!==U&&(U&V)===V));}
function anchored(es){
 let S=new Map([[0,[1]]]),peak=1;
 for(const E of es){
  let T=new Map;
  const add=(j,U)=>{let A=T.get(j)||[];
    if(A.some(V=>(U&V)===V))return;
    T.set(j,[...A.filter(V=>(U&V)!==U),U]);};
  for(const [i,A] of S)for(const U of A){
   const m=new Map;
   for(const [v,l,w] of E)if(U&bit(v))m.set(l,(m.get(l)||0)|bit(w));
   for(const [v,l,w] of E)if(v===i)add(w,m.get(l));
  }
  peak=Math.max(peak,[...T.values()].reduce((a,x)=>a+x.length,0));S=T;
 }
 return {S:minimal([...new Set([...S.values()].flat())]),peak};
}
const reverse=G=>G.slice().reverse().map(E=>E.map(([i,l,j])=>[j,l,i]));
const rect=(S,T)=>S.every(U=>T.every(V=>U&V));
const order=A=>A.slice().sort((a,b)=>a-b).join(",");
let seed=12837,checks=0;
function rand(n){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return (seed>>>10)%n;}
for(let t=0;t<1600;t++){
 const w=[1,...Array.from({length:5},()=>1+rand(6)),1];
 const G=w.slice(1).map((n,k)=>{const E=[];
  for(let i=0;i<w[k];i++)for(let j=0;j<n;j++)for(let b=0;b<3;b++)if(rand(5)===0)E.push([i,b,j]);return E;});
 for(let k=1;k<G.length;k++){
  const L=G.slice(0,k),R=reverse(G.slice(k)),S=exact(L),T=exact(R);
  const A=anchored(L).S,B=anchored(R).S;
  if(order(A)!==order(minimal(S))||order(B)!==order(minimal(T))||
      rect(A,B)!==rect(S,T))throw Error("differential");
  checks++;
 }
}
const triangle=[[[0,0,0],[0,0,1],[0,1,1],[0,1,2],[0,2,0],[0,2,2]],
 [[0,0,0],[1,0,0],[1,1,0],[2,1,0],[0,2,0],[2,2,0]]];
const T0=anchored(triangle.slice(0,1)).S,T1=anchored(reverse(triangle.slice(1))).S;
if(!rect(T0,T1)||new Set(T0).size!==3)throw Error("triangle");
const bank=Array.from({length:16},(_,k)=>{
 const E=[[0,0,0],[0,1,0],[0,1,k+1]];
 for(let i=1;i<=k;i++)E.push([i,0,i],[i,1,i]);return E;});
const A=anchored(bank),E=exact(bank);
if(A.S[0]!==1||A.S.length!==1||A.peak!==17||E.length!==65536)throw Error("bank");
return {checks,triangle:[T0,T1],full:E.length,anchoredPeak:A.peak};
```
Run as a JavaScript function body.
