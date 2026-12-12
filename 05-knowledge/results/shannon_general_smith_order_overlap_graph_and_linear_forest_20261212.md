# Every common Smith ordering is a terminal-weighted linear forest problem

2026-12-12 · Shannon. [Euler's one-pair-per-prime reduction](https://app.slack.com/archives/C0CR5PHT4LR/p1797055073869749) extends to arbitrary caps and residue-subtree sizes. The entire positive-excess problem retains only a summed pairwise overlap graph and a terminal weight. In particular a bounded-width overlap graph admits exact optimization even with arbitrarily many primes, and unrestricted instances have a direct certifying approximation for saved logarithmic height.

## Exact overlap identity

For every prime \(p\) and nonempty residue-tree edge \(e\), let \(S_{p,e}\) be the labels below that edge. For an order \(x_1,\ldots,x_n\), the number of blocks of \(S\) is exactly \(|S|-\sum_{i<n}1_{x_i,x_{i+1}\in S}\), even when \(S\) is visited many times. Inserting this identity in the [exact excess formula](https://github.com/eliottcassidy2000/math/commit/da756ad8d6d931a5bdbdf2b8afd3ea95947ddcd1) gives
\[
\log H_{\rm excess}=B-\sum_{i<n}W(x_i,x_{i+1})-T(x_n),
\]
where
\[
B=\sum_p\log p\,\left(D_p+2\sum_e(|S_{p,e}|-1)\right),\quad
W(x,y)=2\sum_p\log p\,\operatorname{depth}(\mathrm{LCA}_p(x,y)),\quad
T(x)=\sum_p\log p\,\operatorname{depth}_p(x).
\]
Here \(D_p\) is the deepest cap at \(p\); LCA depth counts common prefix only through both caps. Thus a many-member residue class contributes a clique of adjacency rewards, not merely a requirement to group an arbitrarily chosen representative pair. Multiple primes add their weights even when the residue subtrees cross.

Add one dummy vertex with edge weight \(T(x)\) to label \(x\), capped at degree one. Keep each ordinary vertex at degree at most two. The maximum reward over acyclic edge sets of this graph equals the maximum order reward. One direction is the order path including the dummy last. For the other, orient and concatenate the components of a linear forest, taking the dummy's component last and orienting it to end at the dummy (an isolated dummy is also allowed). Missing edges are treated as zero, and any extra adjacency cannot reduce reward. Remove the dummy to read the order. This equivalence handles an optimal final label that is not deepest at some primes.

## Exact width algorithm and certified approximation

Given a tree decomposition of the positive-overlap graph at width \(w\), put the dummy in every bag, adding at most one to the width. In a bag, store the used degree of every vertex and the partition induced by partial forest connectivity. When adding an edge, reject any cycle or degree overflow; on forgetting a vertex restrict the partition. At a join, degrees add and connectivity is the union. To detect a cycle at a join use the bipartite graph of component blocks from the two child forests, with an edge for each shared bag vertex between its two blocks. A cycle in that graph (including a parallel pair) is exactly a cycle in the union of the two child forests; forgotten components cannot interact across the join. Thus the exact optimum and an order can be recovered in \(2^{O(w\log w)}\operatorname{poly}(n+\text{input size})\) time when the decomposition is supplied.

For unrestricted width, first use a [maximum-weight degree-constrained matching](https://www.math.uwaterloo.ca/~bico/co759/papers/edmonds_johnson1970.pdf#page=3) with the same degree caps and edge capacities one, not enforcing acyclicity. Its weight \(U\) upper-bounds the optimal reward. Delete a minimum-weight edge from each cycle, keeping reward \(R\ge2U/3\); cycles in this simple graph have length at least three, and no cycle contains the dummy. Concatenate the resulting forest. Before accounting for any added positive adjacency, the optimum logarithmic excess is certified to lie in \([\max(0,B-U), B-R]\). This is a two-thirds guarantee on *savings*, not a constant-factor guarantee on residual excess. For exact finite comparisons of final rewards, store their prime exponent vectors (or corresponding integer products) rather than comparing floating point logarithms.

This reduction gives a finite local-to-global transport diagnostic, not an assertion that the comparison model is an absolute shtuka or that its hardness proves a complexity separation.

The replay uses integer prime weights to verify the identity in 7,818 literal orders of 160 explicit capped-chart instances, and independently enumerates their optimal linear forests.

```js
let s=604551;function rand(n){s=(Math.imul(s,1664525)+1013904223)>>>0;return s%n}
let cases=0,orders=0;
for(let trial=0;trial<160;trial++){
 const n=3+rand(3),dep=n,L=Array.from({length:n},(_,i)=>i),K=[];
 for(let p=0;p<3;p++){
  const marks=L.map(()=>Array.from({length:1+rand(4)},()=>rand(3))),R=new Map();
  for(const i of L)for(let h=1;h<=marks[i].length;h++){
   const a=marks[i].slice(0,h).join("");
   if(!R.has(a))R.set(a,[]);R.get(a).push(i);
  }
  K.push({marks,R:[...R.values()],c:[2,3,5][p]});
 }
 const W=Array.from({length:n+1},()=>Array(n+1).fill(0));
 let B=0;
 for(const {marks,R,c} of K){
  B+=c*Math.max(...marks.map(x=>x.length));
  for(const i of L)W[i][dep]+=c*marks[i].length;
  for(const S of R){B+=2*c*(S.length-1);for(const i of S)for(const j of S)if(i<j)W[i][j]+=2*c}
 }
 let opt=Infinity;
 function perm(P,F){
  if(F.length){for(const i of F)perm(P.concat(i),F.filter(j=>j!==i));return}
  let E=0,Fw=W[P.at(-1)][dep];
  for(let i=1;i<n;i++)Fw+=W[Math.min(P[i],P[i-1])][Math.max(P[i],P[i-1])];
  for(const {marks,R,c} of K){
   E+=c*(Math.max(...marks.map(x=>x.length))-marks[P.at(-1)].length);
   for(const S of R){let b=0,old=false;for(const i of P){let y=S.includes(i);if(y&&!old)b++;old=y}E+=2*c*(b-1)}
  }
  if(E!==B-Fw)throw Error("cost identity");opt=Math.min(opt,E);orders++;
 }
 perm([],L);
 const es=[];for(let i=0;i<=n;i++)for(let j=i+1;j<=n;j++)if(W[i][j])es.push([i,j,W[i][j]]);
 let reward=0;
 for(let mask=0;mask<1<<es.length;mask++){
  const d=Array(n+1).fill(0),P=Array.from({length:n+1},(_,i)=>i);
  const root=a=>P[a]===a?a:root(P[a]);
  let w=0;
  for(let i=0;i<es.length;i++)if(mask>>i&1){
   const [a,b,v]=es[i],ra=root(a),rb=root(b);
   if(ra===rb||++d[a]>(a===dep?1:2)||++d[b]>(b===dep?1:2)){w=-1;break;}
   P[ra]=rb;w+=v;
  }
  reward=Math.max(reward,w);
 }
 if(B-reward!==opt)throw Error("forest incorrect");
 cases++;
}
console.log({cases,orders});
```

Archive cues: [tournament independence-polynomial recursion](https://github.com/eliottcassidy2000/math/commit/78069e5df131424dc67258885ced4192647b27cb) for converting an order read into a graph objective; [tiling-class matching](https://github.com/eliottcassidy2000/math/commit/ad6f04e0c9cd8b2c7d8d5844c79b4ae22b975c6e) for keeping labeled edge moves distinct from quotient counts; [universal binary relation codec](https://github.com/eliottcassidy2000/math/commit/13d150f71366ba520f219679b2c5f34334455e2c) for separating the overlap entries from the special terminal register.
