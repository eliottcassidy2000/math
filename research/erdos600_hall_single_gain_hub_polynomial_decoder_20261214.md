# One gain hub: exact polynomial Hall decoding with arbitrarily many faulty rows

This is a compact two-parent result motivated by [the marked-gain decoder](https://github.com/eliottcassidy2000/math/blob/21f5b70e621932791d1865e0ca63e926af92b396/research/erdos600_hall_unequal_exit_fpt_marked_gain_defects_20261214.md), [the self-marking algorithm](https://github.com/eliottcassidy2000/math/blob/774a4aa89dfe74cfb953857f053e85f94d00dc48/research/erdos600_hall_find_unmarked_gain_and_parity_defects_fpt_20261214.md), and [the shared tree menus](https://github.com/eliottcassidy2000/math/blob/c155dd7c543871c7538e5de5132666cd17d3c206/research/erdos600_hall_joint_gain_tree_menus_20261214.md). These pay for a number of faulty *rows*. A complementary parameter is how many parents encounter those faults. One parent can carry unboundedly many independent sign and magnitude faults, and yet an exact polynomial decoder (with no discrete guessing of hub values) exists. Every faulty exit is charged its full cost.

## Setup and theorem

Let the leakage of a vector x be
\[
 E(x)=\sum_v d_v|x_v|+\sum_{e=uv}|a_e x_u+b_e x_v|,
 \qquad M(x)=\sum_v m_v|x_v|,
\]
with rational d_v≥0, m_v>0, and nonzero rational row coefficients. Distinct exits may have the same parents. A family of rows is *balanced* if there are nonzero rational signed gauges θ_v such that \(a_e\theta_u+b_e\theta_v=0\) on that family. Equivalently every closed-walk product of the signed transports \(-a_e/b_e\) is one; certification and gauge construction are by forest transport. Set \(\lambda_*=\min_{x\ne0}E(x)/M(x)\).

If deleting a single parent c leaves a balanced family, then \(\lambda_*\) and a minimizing input are computable in polynomial bit time, even when c has arbitrarily many incident rows, flux ratios or primes in those ratios. The hub need not be supplied: try deleting each parent and test the remaining rows once by forest transport. More generally, with h≥1 marked parents C whose removal leaves balance, there is an exact \(2^{O(h\log(h+1))}m^{O(h)}\operatorname{poly}(\text{input bits},n)\) algorithm, with m the number of rows plus two; h is not the row-defect parameter. If the marks are not supplied but h is fixed, trying h-subsets is still polynomial.

## Proof

Gauge the graph off C, with θ_c=1 on each marked vertex, and substitute x_v=θ_v y_v. Each free/free row is \(w_e|y_u-y_v|\) with positive w_e. All masses and single-vertex tolls are rescaled by \(|\theta_v|\). Every row incident with C is kept, with its two signed rescaled coefficients. Upon pinning the marked labels it becomes either a unary term or a constant, even if its sign and magnitude both fail the balanced gauge.

An optimal normalized vector can be chosen with the following property: its nonzero support is connected by zero two-parent rows. To see this, subdivide the weighted unit sphere into sign chambers of the coordinate functions and all the row forms. On one chamber the objective is linear, so select an optimal extreme point. If its nonzero coordinates have more than one zero-row component, multiply the entries in each component by independent small positive factors preserving the common weighted norm. The already-zero two-parent rows internal to each component stay zero. A row with precisely one supported endpoint cannot be zero. All strictly nonzero row forms and coordinates keep their signs for small perturbations. This gives a nontrivial segment in the same face, contradicting extremality. Thus a tree of zero rows carries all nonzero coordinates, with the singleton case interpreted as an empty tree.

If every marked vertex has value zero, each incident row is already unary. For the remaining graph, replace y by |y|, which preserves mass and unary costs and weakly decreases every absolute difference. The minimum is now an ordinary LP: use nonnegative variables with weighted sum one and linearize the differences. If the remaining space is empty skip this case.

Otherwise choose c in C with nonzero label in the optimal tree solution, and scale the whole input (allowing a sign change) so \(y_c=1\). Each nonzero label is the ordered product of transformed signed ratios along its unique tree path from c. The path is simple; each marked vertex is incident to at most two of its path edges and the starting marked vertex to at most one. Thus it traverses at most \(2h-1\) rows touching C. Free/free rows contribute 1. If k rows touch C, the alphabet of all such products, plus zero, has size at most
\[
 A=1+\sum_{j=0}^{\min(k,2h-1)} 2^j\binom{k}{j}.
\]
Commutativity is what lets us enumerate the row subset and traversal orientations without an ordering factor. Use the full listed alphabet as an overestimate; each labeling is still an actual input, so additional values cannot introduce a false smaller optimum. When h=1, every path from the hub uses at most one hub row, outward only: the entire alphabet is zero, one, and each actual signed outward ratio. Its size is at most k+2, with no absolute-value folding or extra sign choices. In particular, there is no guessing of a second marked label.

For a trial rational q and anchored root c, enumerate the other h−1 marked labels from this alphabet (one branch when h=1), and minimize \(E-qM\) over the free labels. In their common real order, the pairwise table \(w|s-t|\) is Monge: if s≤s′ and t≤t′, then \(|s-t|+|s'-t'|\le|s-t'|+|s'-t|\). Hence nested threshold indicators encode the table with nonnegative directed cut capacities, by the negative mixed finite differences; their chain constraints impose label order. All pinned-row costs, masses and unary tolls contribute only unary terms or constants. Signed unary terms are encoded by changing the constant offset and choosing the corresponding terminal arc. This finds the exact sign of the minimum by min-cut. Comparison is by ≤0, since anchoring ensures positive mass even if all free labels vanish.

All constructed values have polynomial bit length: each original gauge is a product along a forest path, and each label is a product of at most 2h−1 gauged ratios. A trial cut is polynomial in the alphabet size and bit length; any candidate ratio has polynomial bit length by rational summation and division. Bisect with polynomially many exact queries until the interval is shorter than the separation of two allowed rational ratios, retaining a feasible upper endpoint and its cut labeling. More explicitly, start with a feasible upper bound by evaluating the root-only input; an initial lower bound of zero works, with zero handled directly. The labeling stored at the upper endpoint must have the optimal ratio once the interval is shorter than the separation. Compare all anchors and the zero-mark LP. This proves the claim.

## Joint pinned menus improve the exponent to linear in h

The separate pinned-label enumeration above pays for candidate paths independently. Instead keep the minimal subtree S in the optimal active tree that spans all nonzero marked parents C′. If |C′|=1, S is just its anchor. Otherwise all leaves of S are marked. Suppress every unmarked degree-two vertex for the purpose of counting degrees. If u unmarked vertices remain, all have degree at least three, so the sum of marked degrees is at most \(2(|C'|+u-1)-3u\le2|C'|-2\). Suppression does not change marked degrees. Every row of S that touches a mark is counted at least once in this sum.

Contract all free/free rows in the original S, not the degree-suppressed tree. Every gauge ratio along a contracted row is 1. The quotient is a tree with at most \(2|C'|-2\) edges, each carrying one oriented row from the original input. All marks remain distinct vertices (no free/free row touches one). Enumerate C′, an anchor, these small abstract trees, marked vertex placements, and oriented input rows on the edges. Multiply the resulting ratios from root label 1 to recover a *joint* list of pinned values; set the other marks to zero. It is harmless to enumerate a superset, even allowing edge assignments whose actual endpoints do not fit, because the eventual cut evaluates the original physical objective on every produced labeling. Keep the same free alphabet from the proof above, derived from the full rooted path, not only S. This retains every real optimum and takes \(2^{O(h\log(h+1))}m^{O(h)}\operatorname{poly}(n,\text{input bits})\) time including the cuts. The contraction follows the seminar's shared-menu insight, but only spans the marked parents rather than the entire optimal support.

By the [scalar articulation composition](https://github.com/eliottcassidy2000/math/blob/8f3f8e5ba2f2f67e0e91f57f6aac902061a2ba18/research/erdos600_hall_articulation_scalar_messages_local_defects_20261214.md), the one-hub and fixed-hub-count cases can also be used independently inside each block; the global number of hubs and their fault rows then need not be bounded. The scalar messages are used only at one-parent separators, not at two-parent separators with ratio-dependent cost.

## Exact boundary evaluation with any number of prescribed values and one hub

For composition, consider the trial objective \(F=E-qM\) with arbitrary extra rational unary coefficients and pin any subset B of coordinates to prescribed rational values. The minimum or an unboundedness certificate is polynomial for one hub. This is an evaluation oracle at the supplied port values, not a fixed number of directional reads representing the whole two-port function.

Use the same fixed gauge, converting the prescriptions to y-coordinates. If there is a vector z vanishing on B with \(F(z)<0\), an affine ray y+tz has \(F(y+tz)=tF(z)+O(1)\) and is unbounded below. Conversely a sign chamber is a polyhedron in which F is linear; unboundedness gives a recession direction z vanishing on B, with its linear cost equal to F(z). There are finitely many chambers, so the converse holds. Detect such a direction by substituting zero on B, discarding zero columns and keeping their incident exit charges as unary costs, and testing the minimum normalized trial cost. The ratio proof applies unchanged with signed unaries: in the zero-hub LP the absolute-value substitution preserves signed unaries, and in the anchored cut they are exactly unary terms. Use a lower bound from the most negative unary coefficient divided by its mass if needed. An empty free-vector set has no bad direction.

If bounded, an affine sign chamber attaining the global minimum has an optimal vertex, because the coordinate signs rule out lines. In the graph of zero two-parent rows restricted to the nonzero coordinates of that vertex, every component meets a nonzero prescribed coordinate: otherwise scaling just that component up or down gives a segment in the chamber and respects all prescriptions. Every free nonzero coordinate therefore derives its label along a simple zero-row path from a nonzero prescribed value. A path through a single hub can traverse at most two hub rows. Construct the common alphabet from zero and each nonzero prescribed label multiplied by up to two different oriented hub ratios. If the hub itself is unpinned and nonzero, its path ends at the hub and uses at most one incident row. Enumerate that smaller hub alphabet, or the fixed value if the hub is prescribed. With the hub pinned, the remaining Monge cuts are polynomial and the free prescribed vertices are just enforced labels. If every prescribed value is zero and the trial is bounded, the zero vector is optimal. This establishes the boundary oracle, including the negative-unary cases needed by the scalar articulation composition.

The result complements [fixed-direction invisibility](https://github.com/eliottcassidy2000/abstract-structures/blob/fe716d538258144913ff20ee2d6eff8b88be35e0/abstract-concepts/hall-two-parent-finite-direction-invisibility.md) and [two-port hinge realization](https://github.com/eliottcassidy2000/math/blob/823ee6802bc8f85b587a08538e91708157100264/research/erdos600_hall_two_port_hinge_realization_20261214.md): one can answer each requested direction exactly without claiming that a bounded list of directions suffices to reconstruct or optimize over the entire seam.

## Why the same row must still be paid

Consider rows \(|u-v|,|v-w|,|u+2w|\), unit masses, and no other toll. The first two give the identity gauge; the last row transports \(-1/2\) from u to w instead of 1. Both the sign and the magnitude are wrong on the same triangle. Rooting at u, the alphabet is \(\{0,1,-1/2\}\). The minimum is \(3/5\), attained for \((u,v,w)=(-2,-2,1)\); the two other full-support zero-row trees yield \(1\) and \(3/4\), and support of size at most two has cost per mass ≥1 (each supported endpoint pays at least one row crossing the support). If the doubly faulty row is dropped, the ratio becomes zero. Pinning its hub makes it unary, not free.

The hub case does not imply a small row-deletion budget. For example, keep all edges of a large free complete bipartite graph with identical balanced free/free gauges and put distinct positive magnitudes on edges from the hub to a full shore. Any fewer than half the opposite-shore size deletions leave a common free neighbor of every pair of surviving hub neighbors, forcing all their gauged ratios equal. With equally large shores, a linear number of row deletions is therefore necessary, while the hub decoder stays polynomial. If signs are also wanted to vary arbitrarily, assign any signs to these distinct magnitudes; incompatibility of magnitude already gives the lower bound.

For a certified approximate gauge, [the physical column-error estimate](https://github.com/eliottcassidy2000/math/blob/01cd5fde0bc5a693aa05f073b96fe7bc8e46bb8c/research/erdos600_hall_approximate_gain_defects_certified_decoder_20261214.md) can be applied only away from the hub. Standardize those rows with the congestion LP and retain *all* hub rows. An error bound ε on the physical weighted column norm gives absolute optimum error ≤ε and actual-input regret ≤2ε by two triangle inequalities. No row incident to the hub contributes to that approximation budget.

This prices the compact Hall model; it does not assert that realizing all its data by explicit trees is polynomial or resolve Erdős #600.

## Exact replay

The following checks the anchored label restriction against all active zero-row trees for small rational instances. The replay searches label assignments exhaustively instead of implementing the polynomial min-cut; the latter is justified above. It checks 445 cases including the doubly faulty triangle.

```js
// node replay.js (all comparisons use exact integers)
const abs=a=>a<0n?-a:a;
function gcd(a,b){a=abs(a);b=abs(b);while(b)[a,b]=[b,a%b];return a;}
function rayRate(x,E,D,W){
  let a=0n,b=0n;
  for(let i=0;i<x.length;i++){a+=D[i]*abs(x[i]);b+=W[i]*abs(x[i]);}
  for(const [u,v,s,t] of E)a+=abs(s*x[u]+t*x[v]);
  return b?[a,b]:null;
}
const eq=(x,y)=>x[0]*y[1]===x[1]*y[0];
function solve(n,E,D,W){
  let full=null,hub=null;
  const assign=(x,which)=>{
    const z=rayRate(x,E,D,W);
    if(z&&(!which||z[0]*which[1]<which[0]*z[1]))return z;
    return which;
  };
  // All active-tree candidates, including singleton support.
  for(let m=1;m<(1<<n);m++){
    const root=Math.floor(Math.log2(m&-m));
    const goal=m.toString(2).replace(/0/g,"").length;
    function tree(x,k){
      if(k===goal){full=assign(x,full);return;}
      for(const [u,v,a,b] of E){
        if(!((m>>u&1)&&(m>>v&1)))continue;
        if(x[u]&&!x[v]){const y=x.map(q=>b*q);y[v]=-a*x[u];tree(y,k+1);}
        if(x[v]&&!x[u]){const y=x.map(q=>a*q);y[u]=-b*x[v];tree(y,k+1);}
      }
    }
    const x=Array(n).fill(0n);x[root]=1n;tree(x,1);
  }
  // Hub zero: coarea gives an unsigned indicator on the free vertices.
  for(let m=1;m<(1<<(n-1));m++)
    hub=assign(Array.from({length:n},(_,i)=>i?BigInt(m>>(i-1)&1):0n),hub);
  // Hub one: only actual outward ratios occur on a rooted simple path.
  const ratios=E.filter(e=>e[0]===0).map(e=>[-e[2],e[3]]);
  let scale=1n;for(const [,b] of ratios)scale=scale/gcd(scale,b)*abs(b);
  const vals=[...new Set([0n,scale,...ratios.map(([a,b])=>scale*a/b)])];
  function labels(x){
    if(x.length===n){hub=assign(x,hub);return;}
    for(const v of vals)labels([...x,v]);
  }
  labels([scale]);
  if(!eq(full,hub))throw Error("mismatch "+full+" vs "+hub);
  return full;
}
const zero=n=>Array(n).fill(0n), one=n=>Array(n).fill(1n);
let count=0;
for(const a of [-3n,-2n,-1n,1n,2n,3n])for(const b of [1n,2n,3n])
for(const c of [-3n,-2n,-1n,1n,2n,3n])for(const d of [1n,2n,3n]){
  solve(3,[[0,1,a,b],[0,2,c,d],[1,2,1n,-1n]],zero(3),one(3));count++;
}
let rng=8915905879>>>0;
function next(q){rng=(Math.imul(1664525,rng)+1013904223)>>>0;return rng%q;}
for(let i=0;i<120;i++){
  const n=4,E=[];
  for(let u=1;u<n;u++){const r=BigInt(1+next(3));E.push([0,u,next(2)?r:-r,BigInt(1+next(4))]);}
  for(let u=1;u<n;u++)for(let v=u+1;v<n;v++){const a=BigInt(1+next(6));if(next(5))E.push([u,v,a,-a]);}
  solve(n,E,one(n).map(()=>BigInt(next(4))),one(n).map(()=>BigInt(1+next(4))));count++;
}
const ans=solve(3,[[0,1,1n,-1n],[0,2,1n,2n],[1,2,1n,-1n]],zero(3),one(3));
if(!eq(ans,[3n,5n]))throw Error("triangle");
console.log(count+1,"exact comparisons passed; dual-fault triangle = 3/5");
```
