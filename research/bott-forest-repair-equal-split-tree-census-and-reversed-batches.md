# The trees that attain the exact batched repair bound

Use the [elimination of old cross-edge rereads](https://github.com/eliottcassidy2000/math/blob/745762728fa0042e06c6625f4b78ce4962a78fa3/research/ramanujan_forest_repair_point_tests_never_help_any_feedback_budget.md). Once the lie has been spent, a tree probe is a truthful edge cut that locates the unknown vertex on one side. A batch of k such cuts gives at most k+1 connected answer components. For a full product of two trees, elimination of point tests and sum additivity reduce the optimum to the two single-tree costs. The following classifies when the information bound is attained, not just the minimum on a path.

## Exact equality for t-way balanced rounds

For N=t^r, t≥2, the minimum possible cost on a tree in r batches is r(t−1). It is attained **exactly** by trees with a recursive hierarchy of t equal connected pieces at each round. Indeed keep a largest answer component after every batch, where the successive cuts have costs k_i (pad unused rounds by zero). Its final size is at least N/∏(k_i+1). If the cost is at most r(t−1), AM–GM bounds this product by t^r, with equality only for k_i=t−1 throughout. If the first split were unequal, keeping the largest piece would make the final size strictly larger than one. The same argument on each equal child forces the whole hierarchy, not just one adversarial branch. Conversely the hierarchy prescribes all cuts.

The edge set for splitting a tree into components all of size s, if it exists, is unique. An edge is cut iff either side has cardinality divisible by s. For a cut edge, that side is a union of blocks. If an edge stays, exactly one block straddles it, with strictly between 0 and s vertices on either side, and every other block lies entirely on one side. This proves the criterion. Applied recursively it makes every hierarchy unique.

Let C(t,r) count the qualifying trees on fixed labels, N=t^r and A=(N−1)/(t−1). Then
```
C(t,r) = N! · t^(tA−2r)/(t!)^A.
```
Partition the labels into t unordered blocks of size s=N/t, give each a qualifying subtree, choose a connecting labeled tree on the t blocks (t^(t−2) choices), and choose the two endpoints for each of its t−1 edges (s^(2t−2) choices). This gives the displayed formula by induction and the uniqueness prevents overcounting. At t=2,r=3 it reduces to the [80,640-tree quadratic-cutoff census](https://github.com/eliottcassidy2000/math/blob/7920e7c0e2989af4686c81dd6c2fb96f36e87838/research/bott-mixing-forest-exact-cross-syndrome-tree-search.md#the-dyadic-tree-census-at-the-exact-odd-cutoff). At t=3,r=2 it gives 1,837,080 trees on nine labels. For two tree factors each of size t^r, the two-factor bound 2r(t−1) is attained exactly when both factors qualify, giving C(t,r)^2 ordered labeled pairs. This uses the truthful spent-lie repair model, not a bound on live noisy probes.

## When the two batch caps can be reversed

Take N=2b and b≥2. A schedule with arities (2,b) is possible iff the tree has an edge bisecting it into two b-vertex halves. A schedule with arities (b,2) is possible iff the tree has a perfect matching, since the first answer must partition it into b adjacent pairs. This is a sharp comparison with the [per-batch path cap rule](https://github.com/eliottcassidy2000/math/blob/3ed1eb1df2c492c469b7a4386e26987b6371844c/research/heraclitus_bott_tree_products_exact_batched_additivity_with_rereads_20261215.md#a-different-constraint-an-arbitrary-cap-in-each-individual-batch): the same total budget can require a different tree architecture.

Let m=floor(b/2). The exact number of labeled trees that support **both orders** is
```
J(2b) = (2b)! · b^(2m−2) / (2 (m!)²).
```
Choose the unordered b-halves and the two endpoints of the unique bisecting edge. A tree has at most one perfect matching (two would differ by cycles). If b is even, the bisecting edge cannot be matched, so each half must have a perfect matching. There are b!/(2^m m!) choices of its pairs. Contract them to m weighted vertices of weight two. By the weighted Prüfer formula the sum of choices of endpoint-labeled connecting edges is 2^m b^(m−2) (one if m=1). Thus a half has b! b^(m−2)/m! possibilities before choosing its joining endpoint. If b is odd, the bisecting edge must be matched. With its joining endpoint prescribed, match the remaining labels into m pairs and contract as before, now with an extra weight-one vertex. This gives (b−1)! b^(m−1)/m! possibilities. In both cases, multiply the half count twice by the joining endpoint choices and by the number of unordered bipartitions to obtain J. Weighted Prüfer here is just the identity Σ_tree ∏_i w_i^deg(i)=(∏ w_i)(Σ w_i)^(k−2), with k the number of contracted vertices.

Thus the 4,6,8,10-site counts are 12, 360, 80,640 and 11,340,000. The six-site count comes from a compulsory crossing matching edge, unlike the even-half construction at eight. This is a concrete difference between the **2 then 3** and **3 then 2** layouts, even though a path can realize either. Direct Prüfer replay below verifies the first three counts.

```js
const fact=n=>{let y=1n;for(let j=2;j<=n;j++)y*=BigInt(j);return y;};
const simultaneous=b=>{const m=Math.floor(b/2);return fact(2*b)*BigInt(b)**BigInt(2*m-2)/(2n*fact(m)**2n);};
const uniform=(t,r)=>{const N=t**r,A=(N-1)/(t-1);return fact(N)*BigInt(t)**BigInt(t*A-2*r)/(fact(t)**BigInt(A));};
function enumerate(n){
 const total=n**(n-2);let both=0;
 for(let w=0;w<total;w++){let x=w,wrd=[],deg=Array(n).fill(1),A=Array.from({length:n},()=>[]);
  for(let j=0;j<n-2;j++){let v=x%n;x=Math.floor(x/n);wrd.push(v);deg[v]++;}
  function link(a,b){A[a].push(b);A[b].push(a);deg[a]--;deg[b]--;}
  for(const v of wrd)link(deg.indexOf(1),v);
  link(deg.indexOf(1),deg.lastIndexOf(1));
  let cut=false;
  function dfs(v,p){let s=1;for(const u of A[v])if(u!==p)s+=dfs(u,v);if(p!==-1&&s*2===n)cut=true;return s;}
  dfs(0,-1);if(!cut)continue;
  const W=A.map(z=>new Set(z));let good=true,left=n;
  while(left){const i=W.findIndex(z=>z.size===1);if(i<0){good=false;break;}
   const j=[...W[i]][0];for(const v of W[j])W[v].delete(j);W[j].clear();left-=2;
  }
  if(good)both++;
 }
 return both;
}
for(let b of [2,3,4])if(BigInt(enumerate(2*b))!==simultaneous(b))throw Error(b);
if(uniform(2,3)!==80640n||uniform(3,2)!==1837080n||simultaneous(5)!==11340000n)throw Error("count");
```
