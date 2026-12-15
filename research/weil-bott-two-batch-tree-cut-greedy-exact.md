# Greedy exact two-batch pricing on arbitrary omitted trees

The [cut-only result and product law](https://github.com/eliottcassidy2000/math/blob/575554aaec6d375b4c74300d12a777f57c6db9a9/research/bott-bounded-feedback-point-reread-elimination-and-product-law.md) reduce a **certified spent-lie, complete-host** branch to the sum of single-tree costs. The reduction, and the path and 3-by-8 examples, were obtained independently in several notes. Here is an explicit polynomial algorithm for two batches on arbitrary trees: for each cap, root the tree once and trim the largest surviving child components first. The cap solver takes O(n log(1+Delta)) time at maximum degree Delta, or linear time on bounded-degree trees.

## Exact formula

Let k_T(s) be the fewest edges whose deletion leaves components of size at most s. A vertex in T can be found in two batches for exactly

    D_2(T) = min_{1 <= s <= n} (k_T(s) + s - 1).

Indeed the first batch partitions the tree into its cut components. Within a remaining component of size t a final batch needs exactly t-1 reads: every still-internal edge has endpoints that only that edge's cut separates. Therefore after any opening cuts the worst final cost is max(t)-1. Conversely, the minimum cap bank can be followed by all edges of the reported component. Two trees in full product cost D_2(A)+D_2(B): at the first cut bank the largest components can occur together, and the final costs add. This does not assume that first-stage components can be made equal. At eight vertices, the path costs four and the star seven.

## The cap solver is greedy, not a knapsack

The proof actually permits arbitrary positive vertex masses and unit cut costs. Fix a cap at least the maximum single-vertex mass. In each rooted subtree record the lexicographic optimum pair (number of cuts, mass still joined to its root), with every component at most the cap. Choose each child's canonical solution. A feasible alternative that uses more cuts inside a child can be replaced by its canonical solution with the child detached at its parent edge, at no extra cost and with weakly smaller parent root mass. If the alternative already detaches that child, the canonical replacement is immediate. If it joins the child and uses the same count, its residual mass is no smaller than the canonical one. Thus an optimum at the parent can use the canonical internal solution in **every** child; only the child-parent cut choices are left.

Start with all canonical child root masses attached. Traverse them in descending order and detach until the cap holds. For any given number of cuts this removes the greatest possible mass, so the first feasible number is minimum and its residual mass is smallest; ties can be broken arbitrarily. A leaf is the base case. This proves the procedure by induction, and storing cut choices reconstructs a bank. Sorting across vertices costs O(n log(1+Delta)); testing all integer caps in the unweighted case costs O(n^2 log(1+Delta)) with O(n) working storage. Positively integer-weighted caps instead admit binary search for the least feasible mass cap at each opening cut budget. The weighted cap solver is a statement about partitioning; it does not make mass-1 a weighted read budget without an admissible final menu.

## What transfers to a Gilbreath comparison, and what does not

The [marked dyadic comparison atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/dyadic-comparison-generalized-erasure-weights.md) distinguishes a signature budget from its physical cells. The [actual mod-192 guard](https://github.com/eliottcassidy2000/math/blob/f77b8c4f6e575451df407d34b87dfd43ad022a1c/research/heraclitus_gilbreath_288_mod192_two_batch_named_labels_20261215.md) further distinguishes deciding a label from identifying the entire placement. A real chart can import this algorithm only if the lie is known spent, its candidate set really is a full product, and every internal separating cut is a legal named query. Arbitrary point-query elimination for identification says nothing automatic about a yes/no guard: a special board 00 versus the three other two-bit boards takes one equality query, but requires two coordinate tests in the worst case. Nor does the complete-rectangle minimum apply if only a sparse mask is possible. No estimate on true consecutive-prime gap sizes or long divisibility runs follows.

The [formerly separate 3-by-8 branch](https://github.com/eliottcassidy2000/math/blob/0af6b6931f5dad0aeda33266ee79c492f2767413/research/bott-mixing-forest-three-eight-exact-two-repair-batches.md) is recovered for the path shapes. The algorithm also evaluates visibly non-path tree presentations without expanding both coordinate products. Independent brute force of every first-cut subset agrees with the greedy solution on all 5,914 increasing labeled trees through 8 vertices (the construction is not a count of all labeled trees).

## JavaScript replay

```js
function greedy(n, edges) {
  const adj=Array.from({length:n},()=>[]);
  for (const [v,w] of edges) { adj[v].push(w); adj[w].push(v); }
  function k(s) {
    function visit(v,p) {
      const children=adj[v].filter(w=>w!==p).map(w=>visit(w,v));
      let cut=0, size=1;
      const masses=[];
      for(const [c,x] of children) { cut+=c; size+=x; masses.push(x); }
      masses.sort((a,b)=>b-a);
      for(let i=0;size>s;i++){size-=masses[i];cut++;}
      return [cut,size];
    }
    return visit(0,-1)[0];
  }
  return Math.min(...Array.from({length:n},(_,i)=>i+k(i+1)));
}
function brute(n,edges) {
  let best=n-1;
  for(let mask=0;mask<1<<edges.length;mask++) {
    const par=Array.from({length:n},(_,i)=>i);
    const root=v=>par[v]===v?v:root(par[v]);
    let k=0;
    for(let i=0;i<edges.length;i++) if((mask>>i)&1)k++;
    else par[root(edges[i][0])]=root(edges[i][1]);
    const sz=Array(n).fill(0);
    for(let j=0;j<n;j++)sz[root(j)]++;
    best=Math.min(best,k+Math.max(...sz)-1);
  }
  return best;
}
let checked=0, examples=[];
for(let n=1;n<=8;n++){
  let range=[];
  function visit(edges) {
    if(edges.length===n-1) {
      const a=greedy(n,edges), b=brute(n,edges);
      if(a!==b)throw Error(JSON.stringify([edges,a,b]));
      checked++;range.push(a);return;
    }
    const v=edges.length+1;
    for(let w=0;w<v;w++)visit([...edges,[v,w]]);
  }
  visit([]);
  examples.push([n,Math.min(...range),Math.max(...range)]);
}
console.log({checked,examples});
```
