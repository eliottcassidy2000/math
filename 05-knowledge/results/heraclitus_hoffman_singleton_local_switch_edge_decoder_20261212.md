# A local switch-edge decoder for all physical Hoffman–Singleton edges

**Proved with exact replay.** The [350-state Hoffman–Singleton saturated switch graph](https://github.com/eliottcassidy2000/math/commit/fac7fd42106716904336c9579b86a629b7cb5b3f) identifies its original edge fibers using just local path counts. This gives a clique-free version of [Hardy's concurrent reconstruction](https://github.com/eliottcassidy2000/math/commit/baaddd9baf73eff9af30ad32321ab1288b68d921). There is no search through cliques on candidate state sets in the decoder.

Let A be switch adjacency and (s,t) any switch edge. It keeps exactly one physical edge e. The entire 20-state fiber of e is

    {s,t} union {x: the two distances to s,t are 2 and 3,
                   with exactly two length-three paths to the farther endpoint}.

Thus both the endpoint-pair union and the deciding path counts are local; all selected x are within distance two of the *set* {s,t}. Running this on the 1,750 switch edges gives 175 distinct fibers, one per physical edge. Each fiber is produced by ten switch edges.

## Two equivalent matrix reads

Let W_{s,x} count common physical edges between states. The seven association colors have common-edge counts 10,1,0,0,0,1,2 in [the original order](https://github.com/eliottcassidy2000/math/commit/fac7fd42106716904336c9579b86a629b7cb5b3f). Exact multiplication shows the colors of distance three have two or six three-step walks, respectively, with only the two-walk color carrying an edge. Every distance-one or distance-two pair has one common edge; distance-four pairs have none. Consequently W_{s,x} is the local read 10 on the diagonal, 1 at distance one or two, 2 at distance three with two geodesics, and 0 otherwise. This also recovers the W in [Euler's Gram identity](https://app.slack.com/archives/C0CR5PHT4LR/p1797068300982949) without taking fifth powers.

For every switch edge (s,t) the exact shared-edge fiber is equivalently

    F_(s,t) = {x : W_{s,x}+W_{t,x} ≥ 3}.

The endpoints give sum 11. All other included states have one 1 and one 2. In a bipartite graph distances to adjacent endpoints differ by one, so these are just the distance-two/three cases above. The exhaustive replay below checks the threshold against the actual common anchor in all 612,500 edge-state triples. It is an exact finite proof for this metagraph, not a proposed universal identity for other matching graphs.

## Recover touching physical edges by squaring once

Deduplicate the fibers, and form the physical compatibility adjacency R: two distinct fibers are joined iff their intersection has size two. (The only other size is zero.) If L is the physical line-graph adjacency, this R has the exact inverse

    20 L = R²−9R−50I−40J.

Here is the algebraic proof of the coefficients. The Hoffman–Singleton vertex adjacency has spectrum 7,2,−3 by its Moore equation, so the unsigned vertex-edge incidence gives line adjacency eigenvalues 12,7,2,−2, the last one arising from its kernel. The [edge compatibility polynomial](https://app.slack.com/archives/C0CR5PHT4LR/p1797068314733109) is R=J+11I+4L−L². On the four spaces it gives eigenvalues 90,−10,15,−1, respectively. Evaluate the proposed inverse polynomial on these four spaces; it returns 20 times the indicated L eigenvalue in every case (including the J term on constants). This proves the inverse. Equivalently two incompatible edges touch iff they have 60 common compatible edges, versus 40 when they are disjoint. The vertices of the parent are the size-seven stars of this line graph, and each state already has its list of ten physical edges from the recovered incidence. The construction therefore retains Hardy's automorphism consequence, without the 20-clique step.

## Exact local replay

Append the following to the [metagraph enumeration](https://github.com/eliottcassidy2000/math/commit/fac7fd42106716904336c9579b86a629b7cb5b3f) after its arrays S, E and R have been formed. In the replay R still denotes that script's *relation colors*, not the compatibility adjacency in the preceding proof. The independent read W starts from adjacency only.

```js
const G=R.map(row=>Array.from(row.keys()).filter(i=>row[i]===1));
const W=[];
for(let s=0;s<S.length;s++){
 let v=Array(S.length).fill(0);v[s]=1;
 const layers=[v];for(let d=1;d<=3;d++){
  v=G.map(row=>row.reduce((sum,i)=>sum+v[i],0));layers.push(v);
 }
 W.push(Array.from({length:S.length},(_,x)=>
   x===s?10:layers[1][x]||layers[2][x]?1:layers[3][x]===2?2:0));
}
const fibers=new Map();let checks=0;
for(let s=0;s<S.length;s++)for(const t of G[s])if(s<t){
 const e=S[s].find(i=>S[t].includes(i));
 const ids=[];
 for(let x=0;x<S.length;x++){
  const yes=W[s][x]+W[t][x]>=3;
  if(yes!==S[x].includes(e))throw Error([s,t,x]);
  if(yes)ids.push(x);
  checks++;
 }
 if(ids.length!==20)throw Error("fiber size");
 const key=ids.join(",");fibers.set(key,1+(fibers.get(key)||0));
}
if(checks!==612500||fibers.size!==175||[...fibers.values()].some(x=>x!==10))
 throw Error("fiber census");
```

This reconstructs one specific small Moore graph from its matching metagraph. It does not imply reconstructibility, let alone existence, for a hypothetical degree-57 graph.
