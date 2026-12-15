# Conditional Moore-57 Ferrers repair needs 51–56 pins

This improves the [48–56 overlap bound](https://github.com/eliottcassidy2000/math/blob/4dfb071bd0539599e9b099470c950b1246417094/research/moore-57-ferrers-48-to-56-pin-bound.md) and extends the [Hoffman–Singleton six-pin calculation](https://github.com/eliottcassidy2000/math/blob/4395e030d2fc659c5190bf8a02b946d8abfb22e2/research/moore-seven-hoffman-singleton-ferrers-exact-six-pin-repair.md). Assume the degree-57 diameter-two Moore graph exists. The result concerns imposed moved/unchanged Ferrers pins, not unknown observations and not existence of the graph.

## The moved pins carry a pair design

Write M for the independent moved set, m=|M|, and U for the u unchanged pins outside its closed-star union. Delete N[M] and U, leaving R of size r>0. Write t_z=|N(z)∩M| for z in N(M). The overlap credit q is
```
q = sum_z (t_z-1) = r+u-3250+58m,
sum_z binom(t_z,2) = binom(m,2).
```
The second equality holds because any pair of moved pins has exactly one common neighbor. In particular 0 ≤ q ≤ binom(m,2). More strongly, for m≥2,
```
q = m-1  (one full block),  or  q ≥ 2m-3.
```
For the second case pick a largest block B=N(z)∩M, of size t∈[2,m-1]. Each pair joining B to M\B is covered by a separate incidence in a block meeting B in exactly one point, because blocks share at most one point. Any such block contributes its number of outside points to q. These cross pairs therefore contribute exactly t(m-t) to the subtotal, in addition to t−1 from B. The minimum of t(m-t)+t−1 on [2,m−1] is 2m−3. The full-block case is precisely M lying in one open neighborhood, and every other block then has size one.

## What the overlap returns to the remaining degree

Each surviving v sees the closed star of each moved pin through exactly one deleted neighbor. If that neighbor is shared by t_z moves, the naive degree debit is too big by t_z−1. For each z in N(M), at most m neighbors of z lie in N[M]: it has t_z moved neighbors, and each of the other moved pins contributes at most one common neighbor with z. Any neighbor in the star of a moved neighbor of z, other than that moved pin itself, would form a triangle. After additionally deleting U, every such z therefore has at least 57−m−u surviving neighbors. Thus the average degree b_R obeys, with k=m+u,
```
b_R ≥ b = max(57−k, 57−m + [(57−k)q−57u]/r).
```
The −57u is a safe bound on edges to unchanged pins. The minimum degree is at least 57−k.

## Hexagon obstruction evaluated with exact integers

If there is no hexagon in R, an ordered pair of endpoints has at most one non-backtracking three-edge path. Paths are simple, overlapping paths would give a triangle or square unless identical, and disjoint interiors would give a hexagon. The endpoints are distinct and not adjacent. Thus the path count is at most r(r−1−b_R).

For the lower bound, start with the uniform directed edge of R, then make two uniform non-backtracking steps. Each successive edge is still uniform: for an edge out of v the deg(v)−1 allowed preceding edges contribute equal transition probabilities summing to one. The walk entropy is log(rb_R)+2 sum_v deg(v)log(deg(v)−1)/(rb_R). Since x log(x−1) is convex for x≥2 (its second derivative is (x−2)/(x−1)^2), Jensen gives at least log(rb_R)+2 log(b_R−1). The support therefore has size at least rb_R(b_R−1)^2. Consequently a hexagon-free remainder must satisfy
```
b(b−1)^2 + b ≤ r−1.
```
Here b≥7 for the budgets under test. All hexagons are induced by girth five, so any one invalidates lasting repair.

This plain integer scan includes **all** nonnegative m,u with m+u≤50, and all feasible r under the displayed pair-design interval. It uses no spectral cutoff and no candidate degree-57 graph. The only surviving tuple is (m,u,r,q)=(50,0,399,49).

```js
const survivors=[];
for (let k=0;k<=50;k++) for (let m=0;m<=k;m++) {
  const u=k-m, d0=57-k;
  for(let q=0;q<=m*(m-1)/2;q++){
    if(m>=2 && q!==m-1 && q<2*m-3) continue;
    const r=3250-58*m-u+q;
    if(r<=0 || r>3250-k) continue;
    const B=BigInt(Math.max(d0*r,(57-m)*r+d0*q-57*u));
    const D=BigInt(r);
    if(B*(B-D)**2n+B*D**2n <= (D-1n)*D**3n)
      survivors.push([m,u,r,q]);
  }
}
if(JSON.stringify(survivors)!=="[[50,0,399,49]]") throw survivors;
```

## Closing the sole tuple, and the rooted upper bound

The tuple is necessarily a single-root move pattern by the pair-design gap. In the Moore graph, the neighbors of a root are branch centers. Each has 56 leaves, and there is a perfect matching between the leaf sets of every two branches. To see this, a leaf x of one branch and the center of a different branch are at distance two and have exactly one common neighbor, necessarily a leaf of that other branch. There are no same-branch leaf edges by girth. Moving a branch center removes its own entire branch and the root, but no other branch. With at least two intact branches, choose two distinct edges of their matching. Their four leaves together with the two branch centers make an induced hexagon. Since 50 moves leave seven intact branches, the sole tuple also fails.

Moving 56 branch centers leaves one star, hence no induced cycle of any length now or after later pins. Thus the conditional imposed-pin interval is **51–56**. The proof does not decide the intervening budgets, nor does it improve the separate unknown-observation lower bound. The natural next step is to apply additional incidence constraints to the mixed and all-moved patterns at 51 pins, separately.
