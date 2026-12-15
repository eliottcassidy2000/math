# Exact batch-capacity trees have a forced equal-block hierarchy

Start with the [all-round cut-only product law](https://github.com/eliottcassidy2000/math/blob/745762728fa0042e06c6625f4b78ce4962a78fa3/research/ramanujan_forest_repair_point_tests_never_help_any_feedback_budget.md) and the [dyadic tree census](https://github.com/eliottcassidy2000/math/blob/7920e7c0e2989af4686c81dd6c2fb96f36e87838/research/bott-mixing-forest-exact-cross-syndrome-tree-search.md#the-dyadic-tree-census-at-the-exact-odd-cutoff). The lie is already spent. A tree bank hides one endpoint, and deleting an edge distinguishes its two sides. Reads within each of at most r batches must be chosen together. For t≥2 and n=t^r vertices, the best conceivable budget is r(t−1), attained by a path. Which branches can replace that path with an arbitrary tree without increasing the budget?

## Exact structural criterion

The budget is attained iff the tree splits into t connected parts of size t^(r−1), each of which recursively satisfies the same condition with r−1 batches. All cuts at every level of this hierarchy are forced.

To prove this, take a deterministic cut strategy, pad with empty batches, and give every feasible child of a batch equal probability conditional on reaching it. A batch using q cuts has at most q+1 possible children, because deleting q edges in a tree makes at most q+1 components (later candidate sets are themselves connected components). Each leaf therefore has probability at least the reciprocal of the product of the q_i+1 along its branch. Under the budget r(t−1), AM–GM bounds that product by t^r. There must be n=t^r nonempty leaves, each identifying a different vertex, so **all inequalities are equalities on every branch**. Every batch uses exactly t−1 cuts, and all its t children have the same number of descendant vertices. This forces the stated hierarchy. Conversely one can simply read the t−1 inter-part edges at each stage.

For uniqueness, write m=t^(r−1). An inter-part edge in any partition into connected m-vertex parts necessarily splits the whole tree into sides divisible by m. Conversely, an edge *inside* such a part splits it into sizes j,m−j with 0<j<m; every other part sits wholly on one side, hence neither global side is divisible by m. Thus the first layer must cut exactly the edges with a side divisible by m. This is a recognition algorithm, not a search for a partition: compute side sizes, cut the forced edges, verify part sizes, and recurse. All levels together take O(nr) time. The two-tree product law transfers the same per-factor criterion to a complete bad-syndrome branch even if cross-edge point rereads are allowed. This does not classify a sparse cross mask.

## Labeled census and density

Let A_(t,r) count qualifying trees on a fixed t^r-label set and A_(t,0)=1. For n=tm with m=t^(r−1),
```
A_(t,r) = n!/[t!(m!)^t] · A_(t,r−1)^t · t^(t−2) · m^(2(t−1)).
```
The factors are the unordered label partition, the trees inside the parts, Cayley's tree count on the t distinguished parts, and the independent endpoint choices for each joining edge. Uniqueness above ensures no overcount. Equivalently
```
A_(t,r) = n! · t^[t(n−1)/(t−1)−2r] / (t!)^[(n−1)/(t−1)].
```
At t=2,r=3 this recovers 80,640. At t=3,r=2 it gives 1,837,080 qualifying banks out of 4,782,969; all qualify with four reads in two batches. Stirling gives, for fixed t and r→∞,
```
A_(t,r) / n^(n−2) = Θ_t( sqrt(n) exp(−λ_t n) ),
λ_t = 1 + [log(t!) − t log t]/(t−1) > 0.
```
The last inequality follows from log(t!) > integral from 1 to t of log x dx. Thus exact batch-capacity equality is exponentially atypical even though many trees meet it at small orders.

This is the connected-tree analogue of the [exact equal-round capacity calculation for dyadic intervals](https://github.com/eliottcassidy2000/math/blob/40380e5b80e132559a1e12d51bcc9c09bb1d8a7b/research/gilbreath-two-audit-bounded-feedback-batch-tradeoff.md): equality forces a genuine hierarchy of equal address sets. The available cuts differ; interval parity or physical dyadic cells are not supplied by this tree count.

## Independent ternary replay

Decode all length-7 Prüfer words on nine labels. In the leaf elimination order, track the number of vertices accumulated on the removed side of each edge. At r=2, the forest of forced cuts has three connected components exactly when it has two divisible-by-three edges; each component size is a positive multiple of three (sum child sizes or subtract their multiples), hence it is exactly three. The replay returns 1,837,080.
```js
function scan(n,t){
  const p=new Uint8Array(n-2),deg=new Uint8Array(n),size=new Uint8Array(n);
  let count=0,total=n**(n-2);
  for(let k=0;k<total;k++){
    let x=k,c=0;deg.fill(1);size.fill(1);
    for(let j=0;j<n-2;j++){let v=x%n;x=Math.floor(x/n);p[j]=v;deg[v]++;}
    for(const v of p){
      const w=deg.indexOf(1);
      c+=+(size[w]%t===0);size[v]+=size[w];deg[w]=0;deg[v]--;
    }
    c+=+(size[deg.indexOf(1)]%t===0);
    if(c===n/t-1)count++;
  }
  return {n,t,total,count};
}
console.log(scan(9,3));
```
