# Two-switch repair needs exactly a cycle, and cubic banks work at the first sizes

2026-12-11. Use [Euler's disjoint-switch tree criterion](https://app.slack.com/archives/C0CR5PHT4LR/p1796985783375989): for each partition of the base edges into k+1 alternating components, the bank graph Q must contain a k-edge matching which projects to a spanning tree on those components. The following holds for every number r of base edges with r≥2k.

* k=1: a connected Q is necessary and sufficient; the least budget is r−1.
* k=2: the least budget is exactly **r**, and every minimizing Q is a cycle.
* Generally there is a bank K_(k,r−k) with k(r−k) edges, as compared with the necessary lower bound ceil(kr/2). This also recovers the balanced maximal-sector construction and handles any smaller sector without needing to discard just one slot.
* At k=3 the lower bound 3r/2 is attained at r=6,8,10,12 by the cubic Möbius ladder. The Petersen graph also attains it at r=10. These last assertions are finite certified controls, not an all-order cubic guarantee.

## All-order arguments

For k=1 the problem is hitting every nontrivial two-way partition, exactly connectivity.

At general k put k selected base labels into singleton components and all other labels into one block. A spanning tree on k+1 vertices cannot join two singleton components by a switch: that would use both of their only available labels and leave the pair disconnected from the others (the k=1 case is separate). Thus every selected singleton needs a neighbor outside the selected k-set. If a label has degree less than k, choose a k-set containing it and all of its neighbors, a contradiction. Therefore minimum degree is at least k.

For k=2, take Q=C_r. Color the vertices by the three blocks. Pick a transition edge of colors A and B. If any transition touching color C is disjoint from that edge, the two give the required projected tree. Otherwise all transitions touching C are adjacent to the chosen edge. There are at least two C-transitions on a cycle, so they are precisely the edges immediately before and after the chosen edge. Since r≥4 these two edges are disjoint and have distinct types AC, BC. This proves sufficiency and the degree bound gives equality. Any extremizer is connected (coarser partitions follow by refining), and is 2-regular by degree equality, so it is a cycle.

For the general bipartite construction, in a partition into k+1 nonempty parts keep all k left slots. Choose k right slots so as to give at least one to each part containing no left slot; there are at most k such parts, and r−k≥k. This gives each part positive total capacity, with exactly k slots of each color overall. Realize the resulting capacities as out- and indegrees of an oriented tree: attach any leaf to a nonleaf with an opposite slot and induct. If no such nonleaf existed, all k opposite slots would lie at k other leaves, contradicting the nonleaf required on k+1>2 vertices. The base case is immediate. Each directed tree edge now uses its own opposite-color pair in Q.

## Exact small cubic replay

List proper partitions by their restricted growth words, and list disjoint three-switch choices before running the partition checks. On 6,8,10,12 labels there are respectively 65,1701,34105,611501 partitions into four nonempty parts. The following verifies every one, with no symmetry reduction or randomness.

```js
function test(n,E){
 const P=Array(n).fill(0),M=[];
 function pack(i,used,A){
  if(A.length===3){M.push(A.slice());return;}
  for(let j=i;j<E.length;j++){
   const [a,b]=E[j],mask=(1<<a)|(1<<b);
   if(mask&used)continue;
   A.push(j);pack(j+1,used|mask,A);A.pop();
  }
 }
 pack(0,0,[]);
 function good(){
  for(const L of M){
   const G=[1,2,4,8];
   for(const j of L){
    const [a,b]=E[j],x=G[P[a]],y=G[P[b]];
    if(x===y)break;
    const z=x|y;
    for(let i=0;i<4;i++)if(G[i]&z)G[i]=z;
    if(z===15)return true;
   }
  }
  return false;
 }
 let count=0;
 function visit(i,max){
  if(i===n){if(max===3){count++;if(!good())throw Error(P.join(""));}return;}
  for(let c=0;c<=Math.min(max+1,3);c++){P[i]=c;visit(i+1,Math.max(max,c));}
 }
 visit(1,0);return count;
}
for(const [n,want] of [[6,65],[8,1701],[10,34105],[12,611501]]){
 const E=Array.from({length:n},(_,i)=>[i,(i+1)%n]);
 for(let i=0;i<n/2;i++)E.push([i,i+n/2]);
 if(test(n,E)!==want)throw Error("ladder");
}
const pet=[];
for(let i=0;i<5;i++)pet.push([i,(i+1)%5],[i,5+i],[5+i,5+(i+2)%5]);
if(test(10,pet)!==34105)throw Error("Petersen");
```
