# Exact powerful-part tails on bipartite graphs with a perfect matching

The [even-cycle tail](https://github.com/eliottcassidy2000/math/blob/06861abd8e847a47d62578bc2bd24b07ad5b87e5/research/riemann-powerful-parts-even-cycle-flat-mode.md) has one free alternating share. For a general bipartite graph G with k vertices in each shore and a perfect matching, there can be several shares and the leftover edges order them. This gives the leading constant and a conditioned law, extending the [optimal-face logarithmic exponent](https://github.com/eliottcassidy2000/math/blob/d8426e9931ab0e07f323417887aaf05d502e3a34/research/erdos367-935-fractional-cover-optimal-face-log-power.md) for this graph class.

Assign a distinct fixed integer offset to every vertex. For a density-random start n let X_v be the square-powerful part at its offset. Ask that X_v X_w≥T on every edge. Keep only edges belonging to some perfect matching, and let their connected components be G₁,…,G_b. For a leftover edge from the left shore of G_i to the right shore of G_j require U_i≥U_j. Let O⊆[0,1]^b be this order polytope.

The natural-density probability is asymptotic to

    H · 2^(−b) vol(O) · (∏_i J(G_i)) · T^(−k/2) (log T)^b.

Here H is the square-carrier Euler factor at every coordinate exponent 1/2, as in the [odd-cycle calculation](https://github.com/eliottcassidy2000/math/blob/9f0485c68d09537df88898f56b7b6493c0ced895/research/hardy-powerful-parts-odd-cycle-joint-tail.md). The rational factors J are defined below. Conditional on the event, the log shares log X_v/log T converge to U_i on the left of G_i and 1−U_i on its right, with U uniform on O. Independently, the O(1) log overshoots on allowed edges are a product of the component cone laws. A leftover edge generally has overshoot of order log T, given by U_i−U_j at that scale.

## Why the components form an order

Fix one perfect matching and collapse its k edges to vertices. Direct each edge from its left endpoint's matched vertex to its right endpoint's matched vertex. An off-matching edge occurs in a perfect matching precisely when that arc lies on a directed cycle: a cycle lets one rotate the chosen matching, and the difference between two perfect matchings splits into such rotations. Thus the components of allowed edges are the strongly connected components. They are balanced, and their quotient is acyclic. In particular O has positive volume, the number of linear extensions divided by b!. The components and the order come from the actual allowed-edge test, not from how one names the fixed matching.

## Internal cone laws

In the square carrier set X_v=u_v a_v² and put x_v=log(a_v√u_v/T^(1/4)). In each allowed component choose a spanning tree containing its fixed matching edges, put w_e=x_l+x_r on the tree edges, and use x at one left anchor as the final coordinate s_i. The transform has absolute determinant one by peeling leaves. Every internal edge sum is a linear form in w, independent of s_i. Let C_i be the cone where all of those sums are nonnegative. Define

    J(G_i) = ∫_(C_i) exp(−Σ_v x_v) ∏_(tree e) dw_e.

The expression in the exponent is independent of s_i since the component is balanced. Average finitely many perfect matchings so every internal edge has coefficient λ_e>0; then Σ_v x_v=Σ_e λ_e w_e, interpreting w_e as its corresponding linear form also on nontree edges. In particular this bounds the sum of all nonnegative tree coordinates with a strictly positive coefficient. So J is finite, positive, and rational (triangulate the rational cone and integrate each product of exponential rays). The normalized measure on each cone gives the internal overshoot vector 2w. This description is independent of the chosen tree.

At bounded tree coordinates, s_i ranges over [−log T/4,log T/4] up to O(1) translations from the fixed u vector and w. A leftover edge from i to j imposes s_i−s_j+O(1)≥0. Use U_i=1/2+2s_i/log T. For fixed w the scaled anchor box converges almost everywhere to O. Its volume factor is (log T/2)^b vol(O). This both proves the uniform order and separates it from the independent internal cone laws.

## Arithmetic passage

The fixed-offset Haar model and its signed square correction h(u) are the ones in the odd-cycle note. Their norm Σ|h(u)|∏√u_v is finite. For fixed u the transformation above contributes T^(−k/2)∏√u_v before the anchor volume is counted. The discrete-to-continuous step remains valid although the anchors run out to log T: first keep tree coordinates bounded and U a fixed distance from 0, 1 and the ordering hyperplanes. All carrier coordinates a_v are then at least a positive power of T for fixed u. On these boxes replacing an integer a_v by any point in [a_v,a_v+1] changes every log coordinate by o(1), and the density a_v^−2 agrees with its cell integral up to 1+o(1). One may further exclude an arbitrarily thin neighborhood of internal cone faces, whose limiting measure is zero.

For uniform domination, extend each discrete sample to the upper product box. All edge tests are monotone, and a_v^−2≤2∫_[a_v,a_v+1] z^−2 dz. Since u_v≥1, every x_v is at least −log T/4; a matched edge at the anchor bounds each anchor interval length by (log T)/2+w_e. The positive coefficients λ on tree coordinates give an exponential bound for their tails even after multiplying these interval lengths. The same boxes bound the mass near anchor endpoints and ordering hyperplanes by a constant times their scaled thickness, after taking the tree cutoff. Thus the comparison and subsequent truncations are uniform under the signed correction's weighted norm; dominated convergence gives H and the stated limits. Natural density is taken first, with fixed graph and offsets. This is not a pointwise upper bound for Erdős #367 or #935.

## Two checks with an explicit geometry

- **K_(k,k).** Separate the left and right minimum coordinates. Choose the two minimizing vertices in k² ways. Their sum v is nonnegative, the other 2k−2 excesses are nonnegative, and their integral is k²∫₀^∞ exp(−kv)dv=k. Thus J=k, giving leading constant kH/2; for **K_(3,3)** it is 3H/2. In the internal limit the two minimizing vertices are independently uniform, v has exponential rate k, and all the other excesses have independent rate one. The edge log overshoots are twice their corresponding sums. This is a load-pattern distinction, not a planarity claim about K_(3,3).
- **A chain of disjoint matching edges joined by one-way leftover edges.** Each allowed component is a single edge with J=1. The shares are ordered statistics of b uniforms rather than independent uniforms, and the constant includes 1/b!. Merely adding those leftover edges keeps the log power but can sharply change the constant.

The replay checks 2,223 named edge incidences against exhaustive perfect matchings in every 3-by-3 bipartite graph with a matching and counts the quotient's linear orders.

```js
function perms(A){return A.length?A.flatMap((x,i)=>perms(A.filter((_,j)=>j!==i)).map(y=>[x,...y])):[[]];}
let K=3, E=perms([0,1,2]),checks=0,types=new Map();
for(let mask=0;mask<1<<(K*K);mask++){
 const edge=(i,j)=>(mask>>(i*K+j))&1;
 const M=E.filter(p=>p.every((j,i)=>edge(i,j)));if(!M.length)continue;
 const p=M[0],H=Array.from({length:K},(_,i)=>Array.from({length:K},(_,j)=>!!edge(i,p[j])));
 for(let k=0;k<K;k++)for(let i=0;i<K;i++)for(let j=0;j<K;j++)H[i][j]||=H[i][k]&&H[k][j];
 const roots=Array.from({length:K},(_,i)=>H[i].findIndex((b,j)=>b&&H[j][i]));
 for(let i=0;i<K;i++)for(let j=0;j<K;j++){
  const allowed=M.some(m=>m[i]===p[j]);
  if(allowed!==Boolean(edge(i,p[j])&&roots[i]===roots[j]))throw Error([mask,i,j]);
  checks++;
 }
 const R=[...new Set(roots)];
 const count=perms(R).filter(v=>roots.every((a,i)=>roots.every((b,j)=>a===b||!edge(i,p[j])||v.indexOf(a)>v.indexOf(b)))).length;
 if(!count)throw Error([mask,R]);
 const key=R.length+":"+count;types.set(key,1+(types.get(key)??0));
}
console.log(checks,[...types].sort());
```
