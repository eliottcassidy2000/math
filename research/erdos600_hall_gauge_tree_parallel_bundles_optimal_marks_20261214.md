# Exact Hall gauge repair on a tree of parallel bundles, including optimal marks

Suppose each unmarked row has two distinct parents and is repaired to equal gauged coefficients, and the underlying **simple** parent graph is a forest (parallel exits allowed). Give parents any positive rational physical masses. The minimum physical column error with at most k rows left untouched is **rational and computable exactly in polynomial time**, with k part of the input and no bound on the number of parallel rows or rational gains. This is about optimizing the **proxy error**, not exact leakage of the original exit matrix, and not [Erdős #600](https://conjectures.io/problems/erdos600-erdos-600-parts-i).

It uses the [full column-budget obstruction](https://github.com/eliottcassidy2000/math/blob/d0a0b51655fb35ee6fdd359138c08faddad96d28/research/erdos600_hall_gauge_error_compact_flow_dual_20261214.md) rather than the worst individual cycle. The [width-one exact leakage decoder](https://github.com/eliottcassidy2000/math/blob/f5fcaf3506286b0147572a2ac37b4b90c175a98e/research/erdos600_hall_width_one_forest_exact_two_state_20261214.md) treats a different objective. Here a boundary message is a nonnegative **budget load**, not a signed trial value.

## 1. Bundle transfer: only the original ratios matter

Orient a bundle from parent u toward child v. Normalize μ_u=1, let t=μ_v/μ_u>0, and write the original coefficients (a_i,b_i)>0. For an unmarked subset I the total gauged mismatch is
```
D_I(t)=Σ_(i∈I) |a_i−t b_i|.
```
In each row the adjustable common gauged value can lie anywhere between its two original gauged values. This splits its mismatch into a charge at u and one at v in any proportions. Thus if the remaining **physical** budgets are P at u and R at v, feasibility is exactly D_I(t)≤P+tR. All charges have been divided by the corresponding parent gauge; the t multiplying the child's budget is essential.

For fixed R≥0 and nonempty I the least parent load is min_t [D_I(t)−tR]_+. Between consecutive old ratios a_i/b_i the expression inside the positive part is affine. Before the first ratio it is strictly decreasing. After the last it is either nondecreasing, or has negative slope and already has nonpositive value at the last ratio (there it equals t(Σb_i−R)−Σa_i). Thus an original ratio always achieves the minimum, including when that minimum is zero. If all rows are marked the load is zero and t=1 suffices.

Now allow up to j marks in the bundle. At a fixed candidate t, the best choice leaves the j largest mismatches uncharged, because those rows are left **unchanged** in the proxy. Taking the minimum over the candidate ratios of *all* rows is exact: an optimal nonempty unmarked subset has a witness ratio from that subset, and the largest-mismatch choice at that ratio can only improve it. This produces
```
M_(uv)(R,j) = min_t [ Σ_(m−j smallest i) |a_i−t b_i| − tR ]_+ ,
```
with m−j clipped below at zero. There is no subset enumeration. Sort residuals once per candidate ratio and tabulate prefix sums.

## 2. The forest recurrence

At trial radius ε each vertex v has physical budget ε d_v. For each subtree rooted at v, map a mark budget j to the minimum load L_v(j) on v from its descendant bundles, satisfying every lower vertex budget; use +∞ for an impossible alternative. A leaf has L_v(j)=0. For child w, allocate marks a to the descendant tree below w and b to the bundle vw. If L_w(a)>εd_w this option is infeasible. Otherwise its least charge at v is
```
M_(vw)(ε d_w−L_w(a), b).
```
Take the least sum over children subject to the total mark budget j. This is an ordinary tree knapsack: min-convolutions over mark counts, not over magnitudes. The transfer is nonincreasing in the child's spare budget, so replacing a child's configuration by its minimum load cannot hurt an ancestor. Gauge scales of child subtrees can then be set independently by the actual chosen ratios, with no cycle consistency constraint between bundles. At each component root require L_root(j)≤εd_root; combine disjoint components by the same budget convolution.

At a successful trial, the stored choices yield the marked rows and a positive rational gauge. Every kept bundle is traversed at ratio 1 or at one of its input ratios. Propagated gauges and all intermediate physical loads use only products and sums along a tree, with polynomial bit lengths. After preprocessing residual sums, a trial takes polynomial time in the number of rows, vertices and k (clamp k by the number of rows).

## 3. Exactness beyond rational threshold bisection

For a fixed choice of all bundle ratios and marks, normalize each component's root gauge to 1; the minimum radius is then a rational LP value with known polynomial bounds on numerator/denominator bit lengths. The transfer proof shows that **every** feasible radius, even a real one, has a configuration in this finite family. Hence the optimum over all positive gauges and marks is the minimum of those rational values. They have a uniform polynomial-bit separation bound. Bisect using the recurrence; when the bracket is narrower than that bound, take a feasible configuration at the upper end and solve its fixed-gauge LP exactly. Its optimum lies in the same bracket, so it is the global optimum. This yields an exact proxy and the marks. The nonnegative physical charges in this result need not satisfy the base problem's nonlinear exact leakage optimizer conditions.

## Shared-parent example

At unit physical masses, take a star with s leaves, each carrying one row (1,1) and one (1,4) in center/leaf coordinates. With leaf budget ε≤3, the two candidate ratios are 1 and 1/4. The center's smallest charge from an unmarked bundle is (3−ε)/4, not a full independent 3/5 charge. One mark removes the mismatch of a whole leaf bundle without changing that marked row's physical coefficients. Thus with budget k the exact error is
```
3(s−k)_+ / ((s−k)_+ + 4).
```
For k=0 it tends to 3. The example with the **same two parents** carrying s copies of both rows instead gives 3s/5. This makes explicit which congestion is packed onto a single parent and which is released to new leaves. A maximum-over-cycles statistic cannot distinguish the two scaling laws.

## Atlas and archive bridge

The [local gauge, quotient-tree and physical error card](https://github.com/eliottcassidy2000/abstract-structures/blob/17cad57a9774d4a60253b65b37d979c51ab65a0a/abstract-concepts/local-gauge-quotient-tree-and-physical-error.md) prompted separating the actual column load from formal gauge transport. The [one-parent Hall articulation message](https://github.com/eliottcassidy2000/math/blob/760db3c147f017ca4c8aa6b68c8b2d0343b90a88/research/erdos600_hall_articulation_scalar_messages_local_defects_20261214.md) suggests the interface, but the positive gauge problem needs a spare budget and a mark counter rather than the signed scalar objective.

- [October compatible odd-cell attachments](https://github.com/eliottcassidy2000/math/blob/f14076d184e6ffa0c631aa4c773aacae4a7ff978/05-knowledge/results/odd_cell_gluing_20261023/README.md) preserve a chart choice through a succession of attachments. Here all compatible child scales are witnessed by literal tree transport, not by independent cycle tests.
- [October arithmetic dependence and graph reconstruction](https://github.com/eliottcassidy2000/math/blob/f14076d184e6ffa0c631aa4c773aacae4a7ff978/05-knowledge/results/unifying_relations_20261028/README.md) distinguishes relation laws from the continuation state. Here the continuation state is the optimized physical load for each mark budget, not the unordered ratio inventory.
- [October split real equality](https://github.com/eliottcassidy2000/math/blob/f14076d184e6ffa0c631aa4c773aacae4a7ff978/05-knowledge/results/session35_dimensions_dualities_20261023/lie/SPLIT_REAL_COROLLARY.md) retains the actual scalar field when passing from a complex model to a real form. The useful contrast here is exact rationality from finite original-ratio witnesses; simply treating ε as another LP coordinate would introduce products and lose that argument.

## Exact replay

48 weighted three-vertex chains, 37 rational trial radii and every possible mark budget: 11,544 exact decisions. Compare the tree recurrence against brute force over all mark subsets and candidate gauge ratios, using every vertex subset's exact mismatch-budget inequality. The replay checks the recurrence, not an unrestricted gauge topology.

```js
function replay(){
 const gcd=(a,b)=>b?gcd(b,a%b):(a<0n?-a:a);
 const q=(a,b=1n)=>{if(b<0n){a=-a;b=-b;}let g=gcd(a,b);return [a/g,b/g];};
 const add=(x,y)=>q(x[0]*y[1]+y[0]*x[1],x[1]*y[1]);
 const mul=(x,y)=>q(x[0]*y[0],x[1]*y[1]);
 const sub=(x,y)=>add(x,[-y[0],y[1]]);
 const cmp=(x,y)=>x[0]*y[1]-y[0]*x[1];
 const abs=x=>x[0]<0n?[-x[0],x[1]]:x;
 const z=q(0n),one=q(1n),sum=xs=>xs.reduce(add,z);
 const D=(R,t)=>sum(R.map(([a,b])=>abs(sub(q(a),mul(q(b),t)))));
 const ratios=R=>R.length?R.map(([a,b])=>q(a,b)):[one];
 const calc=(R,j,rem)=>{
  if(cmp(rem,z)<0n)return null;
  let best=null;
  for(const t of ratios(R)){
   const a=R.map(([x,y])=>abs(sub(q(x),mul(q(y),t)))).sort((x,y)=>cmp(x,y)>0n?-1:cmp(x,y)<0n?1:0);
   let v=sub(sum(a.slice(j)),mul(t,rem));
   if(cmp(v,z)<0n)v=z;
   if(best===null||cmp(v,best)<0n)best=v;
  }
  return best;
 };
 let tests=0;
 for(let seed=0;seed<48;seed++){
  const A=Array.from({length:2+(seed&1)},(_,i)=>[BigInt(1+(seed+3*i)%7),BigInt(1+(3*seed+5*i)%11)]);
  const B=Array.from({length:3},(_,i)=>[BigInt(1+(2*seed+5*i)%11),BigInt(1+(seed+2*i)%7)]);
  const configs=[];
  for(let mask=0;mask<1<<(A.length+B.length);mask++){
   const a=A.filter((_,i)=>!(mask>>i&1)), b=B.filter((_,i)=>!(mask>>(i+A.length)&1));
   const marks=A.length+B.length-a.length-b.length;
   for(const t of ratios(a))for(const s of ratios(b)){
    const dm=[D(a,t),mul(t,D(b,s))],mu=[one,t,mul(t,s)];
    configs.push({marks,need:Array.from({length:7},(_,i)=>{
     const mask=i+1,load=sum(dm.filter((_,j)=>(mask&(3<<j))===(3<<j)));
     const cap=sum(mu.filter((_,j)=>mask>>j&1));
     return q(load[0]*cap[1],load[1]*cap[0]);
    })});
   }
  }
  for(let p=0;p<=36;p++){
   const e=q(BigInt(p),5n);
   for(let k=0;k<=A.length+B.length;k++){
    let yes=false;
    for(let j=0;j<=k;j++){
     const C=calc(B,j,e); if(C===null)continue;
     const M=calc(A,k-j,sub(e,C));
     if(M!==null&&cmp(M,e)<=0n){yes=true;break;}
    }
    const brute=configs.some(x=>x.marks<=k&&x.need.every(t=>cmp(t,e)<=0n));
    if(yes!==brute)throw Error([seed,p,k]);
    tests++;
   }
  }
 }
 console.log({tests});
}
replay();
```

## Addendum: no-mark gauge repair without bisection

When k=0 the entire physical-load profile can be propagated with only linearly many breakpoints, a gauge-repair counterpart to [Riemann's forest leakage price curves](https://github.com/eliottcassidy2000/math/blob/ad5f4ce6c431549eda97b009951d4a2e54f0e22b/research/erdos600_hall_forest_strongly_polynomial_price_profiles.md). For a bundle of m rows the map R↦M(R,0) is the positive part of the lower envelope of m affine lines with strictly negative slopes. It is continuous, nonincreasing, and has at most m breakpoints, including any crossing of zero. At child v, the remaining budget R_v(ε)=εd_v−L_v(0) is continuous and strictly increasing wherever all descendants are feasible, since the child messages are nonincreasing and d_v>0. It meets each bundle breakpoint at most once. Restricting to R_v≥0 truncates the domain to a ray; the new endpoint costs at most one extra breakpoint. Hence each bundle contributes at most m+1 breakpoints in addition to the inherited descendant breakpoints, and merging the inputs of one vertex just takes the union of its children's lists. The exact root threshold is found by one final crossing with its strictly increasing remaining budget. All operations use rational affine pieces and comparisons, with polynomially many arithmetic operations independent of bit lengths, and polynomial-size intermediate rationals. This sharpening is for fixed marks or k=0 only. Choosing marks jointly still uses the preceding polynomial bit-time algorithm; minima over allocations need not preserve the same breakpoint bound.

## Addendum: fixed marks without bisection

With marks fixed, the entire physical-load profile can be propagated with only linearly many breakpoints, a gauge-repair counterpart to [Riemann's forest leakage price curves](https://github.com/eliottcassidy2000/math/blob/ad5f4ce6c431549eda97b009951d4a2e54f0e22b/research/erdos600_hall_forest_strongly_polynomial_price_profiles.md). The bundle map R↦M(R,0), after excluding the marked rows, is the positive part of the lower envelope of its m old-ratio lines, with at most m breakpoints including a zero crossing. It is continuous and nonincreasing. The remaining budget εd_v−L_v(0) is continuous and strictly increasing on the feasible ray for the children. It meets each bundle breakpoint at most once; cutting off negative remaining budget adds at most one domain endpoint. Each bundle contributes at most m+1 new breakpoints and summing child functions only merges their lists. Solve one final linear crossing at each root. This takes a polynomial number of rational arithmetic operations independent of coefficient bit lengths, with polynomial-size intermediate rationals (each affine coefficient is a sum of original load coefficients transported along tree paths). This argues for fixed marks or no marks only, not the joint mark search.
