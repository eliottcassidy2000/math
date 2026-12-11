# Forest-local threshold repairs and the Petersen gain census

2026-12-11. [Hadamard's support truncation](hadamard_threshold_cycle_repairs_all_orders_20261211.md) restricts every optimal repair of a graph of maximum degree Δ to at most 2Δ+1 active labels. Euler's sharp general clique-budget bound is quadratic in Δ. When every active support is acyclic, the exact budget drops to Δ. The nearest signs can then be counted without searching any threshold words.

Let G have maximum degree Δ≥2 and girth greater than 2Δ+1 (forests count as infinite girth). Then the threshold edit distance is |E(G)|−Δ. For each vertex v of degree Δ, define

    A(v) = 1
      + sum_(u~v) (2^(deg(u)-1)-1)
      + sum_(u~v) sum_(w~u,w≠v) (2^(deg(w)-1)-1).

The number of distinct nearest signs is exactly sum A(v) over the maximum-degree vertices. For Δ-regular graphs of this girth it is n[1+Δ²(2^(Δ−1)−1)], giving 5n in degree two and 28n in degree three. This is a sign-arrangement statement.

## One dominating vertex and a tree accounting identity

Write S for the nonisolated support of a candidate threshold graph H; H[S] is connected with a dominating vertex v. Let d=deg_(G[S])(v) and k=|S|. The saving over deleting every input edge is

    gain(H) = 2d-(k-1) + |E(G[S]-v)| - dist(H-v,G[S]-v),

where the remaining distance is on S minus v. Since G[S] is a forest, its remaining edge count is at most k−1−d, so gain≤d≤Δ. The Δ-star at any maximum-degree vertex attains equality. Equality requires G[S] to be a tree, d=Δ and H-v to equal G[S]-v. A threshold forest consists of a single star and isolates, or is empty: no triangle or induced pair of disjoint edges is allowed. Therefore G[S]-v is either empty or one star plus isolates. Exactly one neighbor u of v lies in that star, since the tree branches at v are disjoint. Because Δ≥2 there is an isolated neighbor of v in H-v whenever it is nonempty, and v is the unique dominating vertex of H[S] (also unique in the Δ-star case). There is no summation over duplicate witnesses.

For each v first choose the bare full star. Otherwise choose the unique u~v in the nontrivial component. It can be the center of a star using any nonempty subset of its other neighbors (a one-edge star is counted here only); or it can be a leaf with center w~u, w≠v, and a nonempty subset of the other neighbors of w. The proposed induced graphs have at most 2Δ+1 labels. High girth ensures all these choices give exactly the intended trees, and they exhaust equality.

The same accounting gives gain≤d+β−(c−1), where β is the cycle rank of G[S] and c its number of components, even for cyclic S. In particular every graph of maximum degree 3 and girth at least 6 has saving exactly 3. Indeed for k≤7 any such graph has at most one cycle: two cycles with no common path need at least eleven vertices, and a theta graph has three paths whose pairwise totals are at least six, hence at least eight vertices. Gain four would require d=3, a connected unicyclic support and distance zero after removing v. If v is not on the cycle then the remainder cannot be a threshold graph (an induced cycle of length at least six remains). If v is on the cycle the remainder is a forest; that cycle would have to close through the remaining single star, so its length is at most four. Both are impossible. The exact high-girth count above is stated only when all supports are forests.

## The Petersen comparison

Use the ten 2-subsets of five labels, adjacent when disjoint. The nearest distance is 12 (saving 3), but there are **520** nearest signs: 10 on four active labels, 60 on five, 270 on six, and 180 on seven. In contrast to the high-girth count, neighborhoods of the marked star now close short cycles and add new optimal branches. The following replays the equality census by deduplicating at each support, not at each elimination order.

```js
const T=[new Set([0])], P=Array.from({length:8},(_,n)=>{
  const L=[];for(let v=1;v<n;v++)for(let u=0;u<v;u++)L.push([u,v,1<<L.length]);return L;
});
for(let n=1;n<=7;n++){
  const A=new Set();
  for(let v=0;v<n;v++){
    const rem=P[n].filter(([i,j])=>i!==v&&j!==v).map(x=>x[2]);
    const star=P[n].filter(([i,j])=>i===v||j===v).reduce((a,x)=>a|x[2],0);
    for(const t of T[n-1]){
      let m=0;for(let x=t;x;x&=x-1)m|=rem[31-Math.clz32(x&-x)];
      A.add(m);A.add(m|star);
    }
  }
  T.push(A);
}
const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
const V=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)V.push((1<<i)|(1<<j));
const expected=[0,0,0,0,10,60,270,180];
for(let k=2;k<=7;k++){
  const opts=[];
  for(const h of T[k]){
    let s=0;for(const [i,j,m] of P[k])if(h&m)s|=(1<<i)|(1<<j);
    if(s===(1<<k)-1)opts.push([h,pc(h)]);
  }
  let count=0;
  for(let S=0;S<1024;S++)if(pc(S)===k){
    const v=V.filter((_,i)=>S>>i&1);
    let a=0;for(const [i,j,m] of P[k])if(!(v[i]&v[j]))a|=m;
    for(const [h,e] of opts){
      const g=2*pc(h&a)-e;
      if(g>3)throw Error("better repair");
      if(g===3)count++;
    }
  }
  if(count!==expected[k])throw Error("support census "+k);
}
```
