# Robust tournament cuts are exactly the scores; puncturing recovers the arrows

In the [robust topology spectrum](https://github.com/eliottcassidy2000/math/blob/b90d2b12c82379b7b612c1eabcc82c15a3d53a89/research/robust_tournament_topology_and_complement_line.md), λ(x,y) is the minimum number of arcs whose deletion makes y unreachable from x. Keep the **named directed** matrices (equivalently all their threshold preorders with the same vertex names), not just the number of components or the multiset of open-set counts. We show exactly what this full data retains and how many one-vertex deletion views repair it.

## Invert the cut spectrum

The fact that scores determine all directed cuts and therefore minimum cuts is part of the [score-sequence theorem of ESA 2026](https://drops.dagstuhl.de/storage/00lipics/lipics-vol388-esa2026/html/LIPIcs.ESA.2026.156/LIPIcs.ESA.2026.156.html). Let d(x) be the outdegree. The cut of a vertex set S has size d(S)−binom(|S|,2): each internal pair consumed exactly one outgoing incidence. Thus for each cut size, choose x and the lightest remaining scores excluding y. Two tournaments with the same named score vector have the same directed minimum-cut matrix.

The inverse is particularly short:
```
λ(x,y) − λ(y,x) = d(x) − d(y).
```
Swapping x for y is a bijection between the eligible directed cuts and changes each cut value by d(y)−d(x). Taking minima gives the equality. Since the sum of scores is binom(n,2), the signed differences reconstruct all scores. One needs only the two directions along any spanning tree of named pairs if reconstruction of the degrees is the goal.

This characterizes the earlier [horned-sphere-inspired loop collision](https://github.com/eliottcassidy2000/math/blob/a5109fcf5f78bdabdd31f7ac50146a7f7365af26/research/alexander-horned-sphere-tournament-cut-blind-loop.md): the robust data cannot distinguish any orientation variation in the same score fiber, even though a flag fundamental group can vary there. For the two seven-cycle Chan–Pak cores, Paley and carousel both have degree 3 at every named vertex, so their complete cut matrices agree even though the Hamilton-path counts are 189 and 175. In a fixed marked host their degree vectors still agree after substituting one seven-block for the other. Thus robust cut matrices are blind to the entire ordinary host profile difference in the [seven-prime carousel comparison](https://github.com/eliottcassidy2000/math/blob/c817013ef450108e26492e73c86104e4b3a7e411/research/horned-monodromy-chan-pak-sevenfold-golden-threshold.md), not just to the detached cores.

## Sharp adaptive cost of single-vertex deletions

Give an observer λ(T). A query at v returns λ(T−v) with all remaining names. The unknown tournament is named. After querying a set D of vertices, **the transcript determines precisely the incident arcs touching D and the named scores of the remaining induced tournament**. Indeed it recovers d in the original board and d in T−v, and for u≠v the difference is 1 exactly when u→v. Conversely, these incident arcs and the original d reconstruct all queried score vectors and therefore all answers.

Hence a given transcript determines the full board if and only if the induced tournament on the unqueried labels is transitive. If it is transitive, its degrees give the unique total order. Otherwise it has a directed triangle, and reversing that triangle produces a different board with identical answers. The minimum certificate for an individual board therefore has size n minus the size of its largest transitive subtournament.

**Worst case n−2, even adaptively.** The upper bound leaves two unseen vertices. For a lower bound, give the observer the original balanced score vector (each score differs by at most one) and maintain balanced scores on the unqueried labels. At each request for a new vertex v, fix its incident comparisons among those labels so this invariant survives.

- An odd remainder of size 2k+1 is regular of score k. Let exactly k of the other vertices beat v. The new scores are k−1 and k, each with multiplicity k.
- An even remainder of size 2k has k high scores k and k low scores k−1. Let precisely the other high-score vertices beat v. If v was high, it beats all k low vertices; if v was low it beats the k−1 other low vertices. All new scores are k−1.

Every balanced vector is realizable: cyclic carousel orientations give regular odd tournaments, and deleting a site from a regular odd tournament gives balanced even ones; relabel for the required names. So all completions consistent with the newly fixed incident arcs give genuine query replies, even though the replies are deletions from the original board, not nested deletions. At three unseen labels the residual scores are (1,1,1), still consistent with both directions of the labeled triangle. No adaptive algorithm with a worst-case budget of n−3 can reconstruct exactly. This is a limit on single-site deletion views, not on other kinds of queries or on deciding only one flag invariant.

## Exact replay

```js
const assert=(p,m)=>{if(!p)throw Error(m)};
const pairs=n=>Array.from({length:n},(_,i)=>Array.from({length:n-i-1},(_,j)=>[i,i+j+1])).flat();
const degree=A=>A.map(r=>r.reduce((a,b)=>a+b,0));
function cuts(A){
 const n=A.length,C=A.map(()=>A.map(()=>Infinity));let N=1<<n;
 for(let s=1;s<N-1;s++){
  let k=0;for(let i=0;i<n;i++)if(s>>i&1)for(let j=0;j<n;j++)if(!(s>>j&1))k+=A[i][j];
  for(let i=0;i<n;i++)if(s>>i&1)for(let j=0;j<n;j++)if(!(s>>j&1))C[i][j]=Math.min(C[i][j],k);
 }
 C.forEach((r,i)=>r[i]=0);return C;
}
function fromScore(d,i,j){
 let v=d[i],best=v,k=1;
 for(const h of d.filter((_,u)=>u!==i&&u!==j).sort((a,b)=>a-b)){
  v+=h-k++;best=Math.min(best,v);
 }
 return best;
}
let checked=0;
for(let n=2;n<=5;n++){
 const E=pairs(n);
 for(let m=0;m<2**E.length;m++){
  let A=Array.from({length:n},()=>Array(n).fill(0));
  E.forEach(([i,j],k)=>{A[i][j]=m>>k&1;A[j][i]=1-A[i][j]});
  let L=cuts(A), d=degree(A);
  for(const [i,j] of E){
   assert(L[i][j]===fromScore(d,i,j)&&L[j][i]===fromScore(d,j,i),'score formula');
   assert(L[i][j]-L[j][i]===d[i]-d[j],'antisymmetric read');
  }
  for(let w=0;w<n;w++){
   let e=degree(A.filter((_,i)=>i!==w).map(r=>r.filter((_,j)=>j!==w)));
   assert(e.every((x,j)=>d[j+(j>=w)]-x===A[j+(j>=w)][w]),'puncture');
  }
  checked++;
 }
}
// For each balanced assignment size 4..40, either chosen score type can be removed.
for(let n=4;n<=40;n++){
 const d=Array.from({length:n},(_,i)=>Math.floor((n-1+(n%2===0&&i<n/2?1:0))/2));
 for(let v=0;v<n;v++){
  const ids=d.map((_,i)=>i).filter(i=>i!==v), wins=new Set();
  if(n%2===0)ids.forEach(i=>{if(d[i]>=(n/2))wins.add(i)});
  else ids.slice(0,(n-1)/2).forEach(i=>wins.add(i));
  assert(ids.length-wins.size===d[v],'chosen score');
  let after=ids.map(i=>d[i]-Number(wins.has(i)));
  assert(Math.max(...after)-Math.min(...after)<=1&&after.reduce((a,b)=>a+b,0)===(n-1)*(n-2)/2,'balanced continuation');
 }
}
console.log({checked});
```
