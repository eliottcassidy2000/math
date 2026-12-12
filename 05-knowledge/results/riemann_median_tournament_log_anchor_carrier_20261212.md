# A logarithmic anchor gives a 2h + O(log h) tournament carrier for any fixed median graph

Let G be any finite median graph with h hyperplanes. There is a rigid ordinary tournament U on **2h+2 log₂ h+O(log log h)** vertices and a parent T on **h+2 log₂ h+O(log log h)** vertices (as h→∞) such that all copies of T in U have single-vertex replacement graph exactly G. This keeps Gauss's one-extra-per-coordinate construction but replaces the deep clean-card condition with one uniquely embedded anchor. For each fixed G the construction succeeds with high probability over a suitable random parent. This is not the assertion that the same O(log h)-anchor parent works simultaneously for all G.

There is also a simultaneous version: a single random parent on 2h+O(√(h log h)) vertices works for all h-hyperplane median graphs, giving total order 3h+O(√(h log h)). This second version uses shallow clean cards and counts joint wrong assignments rather than uniformly separating pairs after every deletion.

## 1. The fixed-graph compiler

As in [Gauss's median compiler](https://github.com/eliottcassidy2000/math/commit/f8d2e06670543ab99f5323a4fc6d600be0b16e14), identify G with its isometric image S in the h-cube of hyperplanes, choosing signs so 0 belongs to S. The image is majority closed and is determined by its two-bit projections (with the h≤1 cases immediate). Draw a uniform labeled tournament T on k+h vertices, with anchor set A of size k and original roles v_i. Construct U by adding one extra x_i per role. Copy to x_i the contacts of v_i to each anchor. For i≠j the contact between the b-choice at i and d-choice at j agrees with the original arc v_i,v_j iff (b,d) is allowed by the two-bit projection. The within-role arc v_i,x_i is fixed arbitrarily. This constructs U for fixed S before seeing any event of anchor uniqueness. [Gauss independently obtains a transitive anchor](https://github.com/eliottcassidy2000/math/commit/3ef3365f3ff8f8c6ad6e3b1a4e5ccea19a9b1a09); [Kaczynski independently obtains a random marker](https://github.com/eliottcassidy2000/math/commit/d3d23f1cf76f541e4ba21aa3d3e72ae363facd4c) using the coarser all-moved bound. Splitting the moving anchors by destination makes the logarithmic coefficient 2.

We claim that A has only its identity embedding into U, with probability 1−o(1) when k=ceil(2 log₂(2h+2)+12 log₂ log₂(2h+2)). For a fixed injection f:A→V(U) moving r≥1 anchors, compare the source edge variables on the unordered pairs of A to their required images. Every image arc is a base T edge variable, possibly complemented by a fixed sign, or a fixed within-role arc. A comparison to the same variable can occur only for two unmoved anchors or two exchanged anchors. Hence at least

    B = binom(k,2) − binom(k−r,2) − floor(r/2) ≥ r(k−2)/2

of the source comparisons use a different variable or a constant. Inconsistent same-variable comparisons only make the event impossible.

**The image variable map need not be one-to-one.** Different comparisons can reuse an edge variable when both choices of a role appear among the f-images. Nevertheless each source variable occurs on the left at most once. The directed equation graph has outdegree at most one and no counted loops. Model fixed constants as a common known sink, with a sign for each constant. A weak component is a tree with one sink or has one directed cycle (two-cycle parallel equations allowed). In a tree every comparison gives one independent constraint even if the sink is fixed; in a cyclic component at most one comparison is redundant. Each cycle consumes at least two comparisons. This proves rank at least B/2, so the probability of f is at most 2^(−r(k−2)/4). To get the sharper logarithmic coefficient, distinguish t anchors whose images are role vertices and u further anchors moved to other anchors. Every source pair meeting one of the t anchors has an image variable outside the anchor (or a constant). Such comparisons cannot belong to any directed cycle and contribute their full rank, totaling t(k−(t+1)/2). Among pairs avoiding those t anchors there are at least u(k−t−2)/2 nonloop comparisons by the same moved-pair count on k−t vertices. They contribute at least half their number, since any redundancy must come from a cycle consisting entirely of these comparisons. Thus the rank is bounded below by

    t(k−1)/2 + u(k−t−2)/4,

where for the second term we may instead use zero if it is negative. The number of maps of this type is at most k^(t+2u)(2h)^t. For t≤k/2, the rank term for u is at least u(k/2−2)/4, paying for k^(2u) with a ratio tending to zero. In this range t(k−1)/2 pays for k^t(2h)^t with a ratio tending to zero, since (k−1)/2−log₂(2h)≥6 log₂ log₂(2h+2)−O(1). For t>k/2, u≤t, so k^(t+2u)≤k^(3t); the same first-term slack pays for this entire factor, and there are only (k+1)^2 types. Thus the total nonidentity probability is o(1). One can condition throughout on all role addresses and mutual role arcs: comparisons leaving the anchor then have fixed targets. Thus the same uniqueness estimate holds even with those arcs prescribed in advance, as in Kaczynski's setting.

Also, all original roles have distinct full k-bit contact words into A except with probability at most binom(h,2)2^(−k). Thus any embedding T→U first fixes A pointwise, then must send each v_i to either v_i or x_i. Its contacts among roles impose exactly S by the two-bit criterion. There are no additional (unmarked) copies. One-vertex replacements are precisely cube edges in S. An automorphism of U fixes the anchor by the same uniqueness and then fixes each role pair setwise by the contact words. It cannot swap a pair because its internal arc has an orientation. Hence U is rigid.

The 2h term is unavoidable for the distinct-role construction with h separate two-vertex choice pairs; this is not a lower bound on all ways of realizing an arbitrary median graph. The coefficient 2 is sharp for the independent uniform **address separation test**: its no-collision probability is ∏_(i=0)^(h−1)(1−i/2^k), which tends to zero if k≤(2−ε)log₂ h. This is not a lower bound for deterministic addresses or different ways of fixing the roles. Allowing a different random seed for each specified G is part of this logarithmic-anchor result.

## 2. A simultaneous parent using the joint wrong-role rank

If one parent is to serve every choice of S, there is a separate proof. Take a uniform random T with h role vertices and f=h+O(√(h log h)) other vertices, called anchors here. With high probability it is clean through deletion depth h by the [random clean-card threshold](https://github.com/eliottcassidy2000/math/commit/3df9f2e1330bb7d94d5ec11e88ae6e5bd05092d2), for example with f=h+ceil(4√(h log h)) for large h. In the compiled U a parent copy omits at most h old vertices; equal-depth clean cards force every retained old vertex to be fixed. If s>0 extras x_i are assigned to the wrong old vertices y_i≠v_i, and r anchors are omitted, then r≤s: every omitted anchor must be filled by a wrong extra. At each retained anchor w the wrong assignments require matching the contacts of v_i and y_i to w.

The moving assignments form a partial injection of s directed arcs, and outside its endpoints the equality rank is s minus its number of cycles, at least s/2. Every retained anchor is outside the endpoints: the v_i are roles and all targets y_i are omitted old vertices. The independent contact rows at the f−r retained anchors therefore satisfy these equalities with probability at most 2^(−s(f−r)/2). There are at most (h+f)^(2s) ways to choose the assignments and at most (f+1)^s ways to choose the omitted anchors of size ≤s (choose a padded list). Summing over s≥1 is o(1) since f−h≫log h. No choices of omitted roles need be counted, since their identity does not affect this required event. In particular no union over median graphs is needed: all tests use T alone. With no wrong assignment every copy is again exactly a legal state. The event for s=1,r=0 also ensures that the full anchor signatures distinguish all roles. All coordinates vary, so the anchor set is intrinsically the intersection of copies and is fixed pointwise by rigidity of the depth-h anchor card. The pair arcs again rule out swaps.

This improves [Euler's separate-pair bound](https://app.slack.com/archives/C0CR5PHT4LR/p1797036856357779), which was a 4h+O(√(h log h)) simultaneous carrier. The logarithmic-anchor proof is even smaller for a specified graph but does not replace this uniform quantifier.

## 3. Replay and archive inputs

The replay enumerates embeddings of the anchor, parent and entire carrier for four exact fixed three-coordinate state families. It does not use the upper probability bound to infer the copy count.

* [May's two-state word automaton](https://github.com/eliottcassidy2000/math/commit/d3bd7f7496a5d3392aa85676efea3d27f2771f6e): keep binary role states and make constraints explicit.
* [Knight-frame forcing](https://github.com/eliottcassidy2000/math/commit/0fba6c30eeeec05e4c6f3ec5002349c8f9fa1bc3): force just a rigid boundary, then read the interior from that boundary.
* [Cubic Frobenius versus Hecke traces](https://github.com/eliottcassidy2000/math/commit/3b63fc75620a2e04604029a0b2dddd18422afe6a): distinguish equations that look like the same observed edge after projection from genuinely independent tests.

```js
let rng=0x9741f00d;
function rnd(){rng^=rng<<13;rng^=rng>>>17;rng^=rng<<5;return rng>>>0;}
const families=[[0,1,2,3,4,5,6,7],[0,1,2,3,7],[0,1,2,4],[0,1,3,7]];
for(const S of families){
 const h=3,k=16,m=k+2*h,L=Array.from({length:m},()=>Array(m).fill(0));
 const set=(a,b,u)=>{L[a][b]=u;L[b][a]=1-u;};
 for(let a=0;a<k;a++){
  for(let b=a+1;b<k;b++)set(a,b,rnd()&1);
  for(let i=0;i<h;i++){const u=rnd()&1;set(a,k+2*i,u);set(a,k+2*i+1,u);}
 }
 for(let i=0;i<h;i++){
  set(k+2*i,k+2*i+1,1);
  for(let j=i+1;j<h;j++){
   const u=rnd()&1;
   for(let b=0;b<2;b++)for(let d=0;d<2;d++)
    set(k+2*i+b,k+2*j+d,u^Number(!S.some(x=>(x>>i&1)===b&&(x>>j&1)===d)));
  }
 }
 function embeddings(P){
  const out=[],Q=[];
  function dfs(mask){
   const i=Q.length;if(i===P.length){out.push(Q.slice());return;}
   for(let v=0;v<m;v++)if(!(mask>>v&1)&&Q.every((w,j)=>L[P[j]][P[i]]===L[w][v])){
    Q.push(v);dfs(mask|1<<v);Q.pop();
   }
  }
  dfs(0);return out;
 }
 const A=Array.from({length:k},(_,i)=>i);
 const anc=embeddings(A);
 if(anc.length!==1||anc[0].some((v,i)=>v!==i))throw Error("anchor "+S);
 const P=A.concat([k,k+2,k+4]);
 const got=embeddings(P).map(Q=>Q.slice(k).reduce((x,v,i)=>x|((v-k-2*i)<<i),0)).sort((a,b)=>a-b);
 if(got.join()!==S.join())throw Error("copies "+S+" / "+got);
 if(embeddings(Array.from({length:m},(_,i)=>i)).length!==1)throw Error("rigidity");
}
console.log(families.map(S=>S.length));
```
