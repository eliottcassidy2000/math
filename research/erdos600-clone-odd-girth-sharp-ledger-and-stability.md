# Exact odd-girth prices and near-extremizers in the Erdős #600 clone model

Work in the [regular one-page batch-clone model](https://github.com/eliottcassidy2000/abstract-structures/blob/d47ff2d0b20784f81d2c9f1b3b15cab32f7bfcfd/abstract-concepts/erdos600-sharp-regular-multiple-clone-retirement-barrier.md), not the unrestricted Erdős #600 extremal problem. The k duplicate sites S and k retired sites W have shortfall
```
δ = (M−e(S)) + 3(M−e(W)+T(W)) + J,   M=floor(k²/4),
```
where J is the mixed old-triangle charge and T(W) counts internal retired triangles. The [first-triangle and bipartite thresholds](https://github.com/eliottcassidy2000/math/blob/8e80524e1e08cfa49c1a0e36dc239adaf2f54f07/research/erdos600-clone-sharp-bipartite-stability-and-first-triangle.md) distinguish the first two defects. Here is the full continuation for triangle-free marked sets with prescribed finite odd girth.

For odd l≥5 put
```
h=k−l,     E(k,l)=l+2h+floor(h²/4),     D(k,l)=M−E(k,l).
```
Then the first possible clone shortfall for odd girth l on S is **D(k,l)**, and for odd girth l on W it is **3D(k,l)**. With both girths prescribed the costs add. These prices are achieved on connected regular one-page hosts at every triangle-degree r≥ceil(k/2), with J=0. For l=5 this recovers the ordinary nonbipartite triangle-free threshold; the new ledger distinguishes each allowed odd girth and which side pays.

## Exact equality: a blow-up of the shortest odd cycle

For a k-vertex graph of odd girth l, take a shortest odd cycle C. It has no chord and every outside vertex has at most two neighbors on it: three or more neighbors have circular gaps at least two, with some odd gap at most l−4. That gap plus the two outside incident edges gives a shorter odd cycle. The outside graph is triangle-free, and hence has at most floor(h²/4) edges. This proves the bound E(k,l).

For equality the outside graph is a balanced complete bipartite graph and every outside vertex has two neighbors on C. The even arc between those neighbors must have length exactly two: the other arc is odd and would otherwise give a shorter odd cycle via the outside vertex. Label the vertex by the midpoint type i, so its two neighbors are i−1 and i+1 on C.

Two adjacent outside vertices must have **adjacent types**. Equal types or types at distance two share a neighbor and produce a triangle. At even cycle distance d≥4, choose the two inward neighbors; their even connecting arc has length d−2, creating an odd cycle of length d+1<l with the outside edge and the two contacts. At odd distance d≥3, choose the two outward neighbors and take the complementary even arc of length l−d−2; this gives an odd cycle of length l−d+1<l. Adjacent types, conversely, are compatible by the cycle blow-up construction. Thus the outside shores have complete adjacency of types across them, and since C has no four-cycle, at least one nonempty shore uses only one type. If both shores are nonempty, the extra vertices can occupy at most three consecutive cycle parts, and their two outside shore totals are balanced. This classifies equality; if at most one outside vertex exists the same construction is immediate.

To realize either ledger price, use a cycle blow-up with balanced extras on two adjacent types at each prescribed marked set, and a balanced complete bipartite marked set when the other side is unrestricted. Their degrees are at most ceil(h/2)+2≤ceil(k/2). Give every edge its own private triangle tip, and join the two components by a triangle through one private tip of each and a fresh vertex. Private-tip degrees remain within the required bound; an unused degree-one tip remains. The connected ternary regularization then reaches every larger required r without disturbing either marked subgraph or adding a mixed marked triangle. The same cycle homomorphism proves the constructed marked graphs have exactly the prescribed odd girth.

## Stability just above each price

Suppose a marked subgraph of odd girth l has e=E(k,l)−j, where **j<floor(h/2)−1**. It can be converted to a complete cycle blow-up by deleting some outside vertices and adding some edges, with the **sum of these two counts at most j**. The cycle itself is retained unchanged. This is not a claim that making these edits in the full host preserves its page constraints.

Indeed the graph outside C has Mantel deficit at most j, so it is already bipartite by the [odd-cycle barrier](https://github.com/eliottcassidy2000/math/blob/8e80524e1e08cfa49c1a0e36dc239adaf2f54f07/research/erdos600-clone-sharp-bipartite-stability-and-first-triangle.md). Fix its bipartition A,B. Write u for the number of absent contacts to C relative to two per outside vertex, and Q for the missing A-to-B edges. The exact marked deficit is
```
j = u + Q + (floor(h²/4)−|A||B|).
```
First remove at most u vertices with missing contacts. Among remaining vertices, every cross pair with incompatible types was already a missing edge. Mark one endpoint per incompatible pair and delete those marked vertices. Pay at most the number of those incompatible pairs in deletions, then pay at most Q minus that number in additions to fill every surviving cross pair. The total is at most u+Q≤j. Both outside shores survive: if the smaller initially has floor(h/2)−z vertices, the balance term is at least z², while total removals are at most j−z²; the remaining smaller shore has at least 2+z²−z vertices. All surviving cross pairs now have adjacent types, so the result has the three-consecutive-part form.

In the clone ledger, the excess above the joint odd-girth price bounds the two marked deficits with weights 1 and 3, and bounds the number of mixed old triangles with weight at least 2. Thus whenever the separate small-deficit hypotheses hold, the two deletion/addition counts obey the same joint weighted shortfall bound.

For comparison, **the first triangle in the retired set costs exactly 3(floor(k/2)−1)** for k≥7: the triangle deletion edge bound loses at least floor(k/2)−2 edges and T(W) contributes at least one more. The sharp first-triangle gadget with opposite outside shores attached to different triangle vertices has exactly one internal triangle, so the same connected construction attains this retired price with no other losses.

```js
function girth(n,E){
 const A=Array.from({length:2*n},()=>[]);
 for(const [u,v] of E)for(let p=0;p<2;p++){A[2*u+p].push(2*v+(1-p));A[2*v+p].push(2*u+(1-p));}
 let b=Infinity;
 for(let v=0;v<n;v++){
  const D=Array(2*n).fill(Infinity),Q=[2*v];D[2*v]=0;
  for(let j=0;j<Q.length;j++)for(const w of A[Q[j]])if(D[w]===Infinity){D[w]=D[Q[j]]+1;Q.push(w);}
  b=Math.min(b,D[2*v+1]);
 }
 return b;
}
for(let l=5;l<=23;l+=2){
 const C=Array.from({length:l},(_,i)=>[i,(i+1)%l]);
 for(let i=0;i<l;i++)for(let j=i;j<l;j++){
  const E=[...C,[l,l+1],[l,(i+l-1)%l],[l,(i+1)%l],[l+1,(j+l-1)%l],[l+1,(j+1)%l]];
  if((girth(l+2,E)===l)!==(j-i===1||j-i===l-1))throw Error("type compatibility");
 }
 for(let h=0;h<=15;h++){
  const m=Array(l).fill(1);m[0]+=Math.floor(h/2);m[1]+=Math.ceil(h/2);
  const B=m.map((k,i)=>Array.from({length:k},(_,j)=>j+m.slice(0,i).reduce((a,b)=>a+b,0)));
  const E=B.flatMap((U,i)=>U.flatMap(x=>B[(i+1)%l].map(y=>[x,y])));
  if(girth(l+h,E)!==l||E.length!==l+2*h+Math.floor(h*h/4))throw Error("sharp marked graph");
 }
}
```
