# Sparse seam edge cuts reduce to eight weighted fibers and singleton rows

Compare the [vertex-cut rule](https://github.com/eliottcassidy2000/math/commit/526e8727b0e5444f9338e3ef6be0a19179c239a5): deleting edited rows can disconnect intact fibers, while deleting edges charges for every remaining attachment. Start with the eight parallel cliques of size s=q/8, and edit k rows by nonzero covectors. Between x and y the baseline adjacency is toggled once for each edited endpoint whose form evaluates to one on x+y. Call nonedited rows ordinary.

**Theorem.** For s≥4k+4, let H be the weighted graph obtained by contracting each ordinary fiber clique to one vertex, leaving every edited vertex separate. Each weight is the actual number of edges between the corresponding vertex sets. Write δord for the minimum degree of an ordinary vertex in the original graph. Its edge connectivity is exactly
[
                  \lambda(G)=\min\{\delta_{\rm ord},\lambda(H)\}.
]
Every minimum edge bipartition either isolates one ordinary vertex or keeps each ordinary fiber intact. In particular its size and all minimizing bipartitions are recoverable from the weighted (8+k)-vertex quotient and ordinary degree minima. The formula covers mixed cheap and transverse edits, and uses zero for a disconnected graph.

**Proof.** An ordinary singleton cut costs at most s−1+k, since ordinary edges lie only in its clique. Two split cliques already cost at least 2(s−k−1)>s−1+k. Splitting any one clique with at least two vertices on both sides costs at least 2(s−k−2)>s−1+k. Thus if the minimum cut splits a clique, there is exactly one minority vertex x in that clique. Moving x back to the majority side removes at least s−k−1 crossing ordinary edges and can create at most k crossing edges to edited vertices. If the rounded cut is nontrivial it is strictly cheaper, a contradiction. Otherwise the cut isolates x. The cuts splitting no ordinary clique are exactly those counted by the quotient. This also classifies all edge bipartitions attaining the minimum, not just the value.

If at least three edits are cheap (nonzero restriction to the common fiber direction K) and s≥8k+4, then **every** minimum edge cut isolates an ordinary vertex. In the quotient each cheap edit attaches to every ordinary fiber with weight at least s/2−k. If the eight fibers are divided between the two sides, every cheap edit cuts at least one such attachment, giving at least 3(s/2−k)>s−1+k. If all fibers are together, any cheap edit on the other side cuts eight attachments. A transverse edit (nonzero covector vanishing on K) on the other side cuts at least four attachments of weight at least s−k, because it toggles four other quotient fibers. All those lower bounds exceed the singleton upper bound.

## Exact first two-cheap-edit values

Let the edited rows be x,y, let d=x+y, and write b,c for their edit forms with nonzero restrictions to K. The two-bit pattern is (b(d),c(d)); “same restriction” means b|K=c|K. For s≥16:
    
| Edited rows | Two-bit pattern and other data | Edge connectivity |
| --- | --- | ---: |
| Different fibers | 00 and same restriction | s−1 |
| Different fibers | all other cases | s−2 |
| Same fiber | 00 | s−4 |
| Same fiber | 01 or 10 | s−3 |
| Same fiber | 11 and independent restrictions | s−3 |
| Same fiber | 11 and same restriction | s−2 |

For comparison, one cheap edit has edge connectivity s/2−1, uniquely detachable at its shortened home fiber. For two cheap edits, the cheapest quotient cut always detaches an ordinary fiber clique: if the two edits lie on opposite sides, the eight cliques each contribute at least s/2−2; if the edits are together with two or more cliques opposite them, those cliques contribute at least 4(s/2−2). Both bounds exceed s+1. The least attachment total of a clique is s−1−max(b(d),c(d)) for distinct home fibers, or s−4+b(d)+c(d) for the same home fiber. Indeed each attachment totals s/2 before removing edited vertices; an edited row's self term is counted for its own home fiber, and the other edited row is counted exactly when its corresponding one-row adjacency would be present.

For distinct fibers the ordinary degree is at least s−2, and a home fiber has an ordinary row of degree s−2 in the 00 case exactly if the restrictions are independent: the no-attachment equations are “own form equals one” and “other form equals zero.” If the forms agree on K and both kill d, these equations are incompatible, and all home vertices have degree s−1. In the common-home 11 case, the no-attachment equations in that fiber require both own evaluations to be one. They are simultaneously soluble for independent restrictions; if restrictions agree their values differ by one on the common fiber. In the independent cases the witnesses are ordinary because an edited vertex's own form at itself is zero. Other ordinary fibers have baseline degree at least s−1 and cannot lower these values. The remaining common-home cases follow directly from the quotient value and the lower bound s−3 for ordinary degrees.

Consequently all fourth-cost masks have edge connectivity s−2; fifth-cost masks realize s−4, s−3, s−2 and s−1; sixth-cost masks realize s−3 and s−2. The cost-level interpretation uses the [two-edit cost classification](https://github.com/eliottcassidy2000/math/commit/5d024b34ce972506c82f2de86ae214a1c7870d04) in its proven rank range; the cut theorem itself only needs the stated size bound and edit promise. Every case still has vertex connectivity two. Edge connectivity refines that vertex invariant, not just the number of edits.

## Replay

At q=128 run nine explicit cases (including all table rows) and 24 seeded mixed cases. The replay computes weighted global cuts on both the full graph and its quotient. Sizes are [7,14,15,14,14,12,13,13,14] for the explicit witnesses.

```js
const q=128,s=q/8,K=7;
function bit(x){let b=0;for(;x;x&=x-1)b^=1;return b}
function graph(edits){
  const E=new Map(edits), A=Array.from({length:q},()=>Array(q).fill(0));
  for(let x=0;x<q;x++)for(let y=x+1;y<q;y++){
    const d=x^y;
    A[x][y]=A[y][x]=Number(!(d&K))^bit((E.get(x)||0)&d)^bit((E.get(y)||0)&d);
  }
  return A;
}
function sw(M){
  const A=M.map(r=>r.slice()),V=A.map((_,i)=>i);
  let best=Infinity;
  while(V.length>1){
    const used=new Set(),w=Array(A.length).fill(0);
    let prev=-1,u=-1;
    for(let j=0;j<V.length;j++){
      u=-1;
      for(const z of V)if(!used.has(z)&&(u<0||w[z]>w[u]))u=z;
      if(j+1===V.length){
        best=Math.min(best,w[u]);
        for(const z of V)if(z!==u&&z!==prev)A[prev][z]=A[z][prev]=A[prev][z]+A[u][z];
        V.splice(V.indexOf(u),1);
      }else{
        used.add(u);prev=u;
        for(const z of V)if(!used.has(z))w[z]+=A[u][z];
      }
    }
  }
  return best;
}
function check(edits,want=null){
  const A=graph(edits), pos=new Map(edits.map(([x],j)=>[x,8+j]));
  const B=Array.from({length:8+edits.length},()=>Array(8+edits.length).fill(0));
  let delta=Infinity;
  for(let x=0;x<q;x++){
    if(!pos.has(x))delta=Math.min(delta,A[x].reduce((a,b)=>a+b,0));
    for(let y=x+1;y<q;y++){
      const i=pos.get(x)??(x&K),j=pos.get(y)??(y&K);
      if(i!==j){B[i][j]+=A[x][y];B[j][i]+=A[x][y]}
    }
  }
  const lam=sw(A);
  if(lam!==Math.min(delta,sw(B))||want!==null&&lam!==want)throw Error(JSON.stringify({edits,lam,want}));
  return lam;
}
const cases=[
  [[[0,8]],s/2-1],
  [[[0,9],[1,17]],s-2],
  [[[0,8],[1,10]],s-1],
  [[[0,8],[1,16]],s-2],
  [[[0,9],[1,8]],s-2],
  [[[0,16],[8,32]],s-4],
  [[[0,8],[8,16]],s-3],
  [[[0,8],[8,24]],s-3],
  [[[0,8],[8,10]],s-2]
];
let seed=53;
const rand=()=>{seed=(Math.imul(1664525,seed)+1013904223)>>>0;return seed>>>16};
const vals=cases.map(([e,w])=>check(e,w));
for(let i=0;i<24;i++){
  const m=new Map();
  while(m.size<3)m.set(rand()%q,1+rand()%(q-1));
  check([...m]);
}
console.log([vals,24]);
```
