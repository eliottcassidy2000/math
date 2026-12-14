# Exact mate-capacity test for the Erdős #151 wedge-blocker model

The [six-cell wedge lemma](https://github.com/eliottcassidy2000/math/commit/7efecc012e58a9d112c9c310b8919597e3c1f25d) excludes a K_(2,3) on simple supports. [Euler's observation in Slack](https://app.slack.com/archives/C0CR5PHT4LR/p1797238370268749) suggests the local converse. Here is the exact criterion **including finite capacities at individual mates**. It gives a constructive orientation test and says precisely when a higher obstruction must use more ambient information than this wedge model. It neither supplies an ambient realization nor resolves unrestricted #151.

Let H be the triangle-free support graph on simple parents, with one representative D_uv for each support uv and simple mate M_w at each w. Call a mark on uv toward w the candidate blocking edge D_uv–M_w. At wedge v–u–w, one must choose at least one of the two marks: uv toward w or uw toward v. Marks at the two sides of the same support conflict if their two receiving mates are connected by a forced mate edge. In this abstraction those forced mate edges are exactly H. Let c_w be the maximum number of chosen marks that M_w can receive.

**Theorem.** If H contains K_(2,3), the wedge constraints already fail without capacities. Otherwise let σ(w) count squares of H through w, and let R be the graph of *lone wedges*: a wedge not contained in a square gives an edge between its two outer vertices. Feasible marks exist if and only if for every U⊆V(H),
```
|E(R[U])| + Σ_(w in U) σ(w) ≤ Σ_(w in U) c_w.
```
When capacities are ignored and exactly one mark is chosen per wedge, the number of solutions is 2^(W−3S), for W the number of wedges and S the number of squares. No realization claim is built into these statements.

## Orientation dictionary

Dropping redundant marks preserves feasibility (a mark has just one wedge obligation because H is triangle-free). Thus we can insist on exactly one choice per wedge. On a square, each of its four wedges chooses one of its two incident supports; a support cannot be chosen at both ends because the two receiving mates are linked by the opposite support. All four edges must therefore be chosen exactly once. Think of a chosen edge as directed out of the vertex selecting it. Each square vertex has outdegree one, hence the square is directed cyclically, in one of two ways. Each vertex's mate receives one mark from that square, **independently of which cyclic direction was chosen**.

A wedge lies in two different squares only if its outer vertices have three common neighbors, which is exactly the K_(2,3) obstruction. With no such subgraph, different squares have disjoint wedges and can be oriented independently (they may share single edges). Any conflict between transverse marks comes from a square: for uv and receiving vertices x∈N(u), y∈N(v), the extra edge xy closes u−v−y−x−u. So no conflict constrains a lone wedge. There is at most one lone wedge with a given pair of endpoints, since a pair with two common neighbors would put both wedges in a square. This proves the uncapacitated count, two choices per square instead of sixteen, with the other W−4S choices free. It also proves that the square marks consume exactly σ(w) capacity at w.

For the remaining choices one may send each lone wedge to either of its outer vertices, paying one unit there. This is an orientation of R with indegree at most c_w−σ(w). Equivalently in a bipartite matching, place each edge of R on the left and c_w−σ(w) copies of each endpoint on the right. Hall's criterion is exactly the displayed internal-edge inequality: for a set of left edges, its neighbor vertices form some U and its size is at most |E(R[U])|; conversely take the entire induced edge set on U. Singleton U also rules out negative capacity. Hence matching finds the marks whenever the test passes.

For K_(2,3), the two rows require four right marks (two of the three positions per row), and the three columns require three left marks. A cell cannot carry both since its two receiving mates are adjacent in the chart. Seven required cells in a six-cell chart is impossible. This persists for a non-induced copy, since extra constraints cannot repair the obstruction.

## Consequence for no-touch degree-nine charts

A simple mate M_w has degree at most eight because its own parent contact is free. One slot goes to that parent and d_H(w) slots go to the forced mate edges along H. Thus c_w≤7−d_H(w) even before other ambient charges. On taking U=V(H), all squares and remaining wedges together cost one edge per wedge, so
```
Σ_w binom(d_H(w),2) ≤ 7|V(H)|−2|E(H)|.
```
In particular the average support degree is at most (√57−1)/2 by Cauchy. The subset inequalities can be stronger than this average. They are necessary for all wedge exchanges to be blocked in an actual graph; their sufficiency is only for the abstract wedge/mate constraints specified above, not for all swaps, degrees of representatives, or absence of triangles involving other ambient vertices.

## Replay

Exhaust all triangle-free labeled support graphs through five vertices. For each, check the uncapacitated count by enumerating every one-mark-per-wedge choice. Compare direct feasible load vectors to the capacity inequalities for five banks, including the no-touch choice.
```js
function probe(n,A){
 const W=[],edges=[];
 for(let u=0;u<n;u++)for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)
  if(A[u][a]&&A[u][b])W.push([u,a,b]);
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(A[i][j])edges.push([i,j]);
 const veto=[];
 for(let i=0;i<W.length;i++)for(let j=i+1;j<W.length;j++)for(let x=0;x<2;x++)for(let y=0;y<2;y++){
  const reads=(w,k)=>[w[0],w[1+k],w[2-k]];
  let [a,b,r]=reads(W[i],x),[c,d,t]=reads(W[j],y);
  if(a===d&&b===c&&A[r][t])veto.push([i,j,x,y]);
 }
 let sq=0,k23=false;
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
  let m=0;for(let k=0;k<n;k++)m+=+(A[i][k]&&A[j][k]);
  if(m>=3)k23=true;sq+=m*(m-1)/2;
 }
 const counts=[0,0,0],choices=new Map();
 for(let s=0;s<1<<W.length;s++){
  if(veto.some(([i,j,x,y])=>(s>>i&1)===x&&(s>>j&1)===y))continue;
  counts[0]++;const load=Array(n).fill(0);W.forEach((w,i)=>load[w[2-(s>>i&1)]]++);
  choices.set(load.join(),load);
 }
 if(counts[0]!== (k23?0:2**(W.length-3*sq/2)))throw Error("count");
 if(k23)return;
 const S=Array(n).fill(0),L=[];
 for(const [u,a,b] of W){
  let w=0;for(let k=0;k<n;k++)w+=+(A[a][k]&&A[b][k]);
  if(w===1)L.push([a,b]);else{S[a]++;S[b]++;}
 }
 for(let i=0;i<n;i++){if(S[i]%2)throw Error("square incidence");S[i]/=2;}
 const budgets=[S,S.map((q,v)=>q+v%2),S.map((q,v)=>q+((17*v+W.length)%4)),S.map((q,v)=>Math.max(0,q+(v%3)-1)),A.map(r=>7-r.reduce((a,b)=>a+b,0))];
 for(const c of budgets){
  const ok=[...choices.values()].some(y=>y.every((x,i)=>x<=c[i]));
  let hall=true;
  for(let U=1;U<1<<n;U++){
   let d=0;for(let i=0;i<n;i++)if(U>>i&1)d+=c[i]-S[i];
   if(L.filter(([a,b])=>(U>>a&1)&&(U>>b&1)).length>d)hall=false;
  }
  if(ok!==hall)throw Error([W,c,ok,hall]);
 }
}
let checks=0;
for(let n=1;n<=5;n++){
 const E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);
 for(let k=0;k<1<<E.length;k++){
  const A=Array.from({length:n},()=>Array(n).fill(0));
  E.forEach(([i,j],p)=>A[i][j]=A[j][i]=k>>p&1);
  if(E.some(([i,j])=>A[i][j]&&A[i].some((x,l)=>x&&A[j][l])))continue;
  probe(n,A);checks++;
 }
}
if(checks!==439)throw Error(checks);
```

## Addendum: the representative budgets on a cycle are an order-ideal problem

The mate-only Hall criterion need not handle simultaneous representative caps, as illustrated by [Hadamard's six-cycle example](https://github.com/eliottcassidy2000/abstract-structures/commit/f8d490071a0428dd19e83b696f800bea21171b56). On a support cycle of any length n≥5, the combined problem does have an exact simple dictionary. Label vertices cyclically mod n. At the wedge centered at i set x_i=1 when representative (i−1,i) pays with a mark to mate i+1, and x_i=0 when representative (i,i+1) pays toward mate i−1. Then the exact two load families are
```
mate j:               x_(j−1) + 1 − x_(j+1),
representative i,i+1: 1 − x_i + x_(i+1).
```
These expressions count all chosen marks; there are no squares for n≥5. Thus a mate capacity of one imposes x_(j−1)≤x_(j+1), and a representative capacity of one imposes x_(i+1)≤x_i. Capacity zero pins the two corresponding variables to opposite values as specified by the load-zero identity, and capacity at least two imposes no condition. After propagating these pins, collapse the mutually implied vertices. Feasible bit words are exactly the upward-closed subsets of the resulting implication poset, with forced values retained. This is the same order-ideal dictionary that governs [oriented tournament shuffle fibers](https://github.com/eliottcassidy2000/math/commit/d1060649fc18cde951d480c5a8f62e1e398fdda3), on a different carrier.

For unit mate caps at every vertex, step-two implication cycles give two choices when n is odd and four when n is even. Unit representative caps at every edge force the entire word constant; exactly two choices remain for both parities. This shows that the two constraints cannot in general be solved by checking just the mate slots, even on very sparse support.

A broader separation that also holds with squares: each cyclic square choice costs one unit at every participating representative, as well as one unit at every participating mate. Thus both types of square debt can be deducted in advance; remaining decisions concern only lone wedges. With general representative capacities the two families of debts on a lone wedge remain coupled, so the mate-only Hall test alone is insufficient.
