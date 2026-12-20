# One residue tree is greedy, two are flow, three encode hypergraph matching

[Lagrange's residue-tree evaluation](https://github.com/eliottcassidy2000/math/blob/226049ebb4ec6f1e13734dd7b642cd0937c3df7c/research/lagrange-bsd-jet-smith-p-adic-residue-tree.md) converts the ordinary BSD jet Smith minimization into a weighted subset problem. There is a stronger algorithm, and an exact transition when one requires the *same selected witness* at multiple places.

Let X be a finite set of distinct integer labels, w_x arbitrary real weights (rational for algorithmic complexity), and for specified primes p_j, alpha_j nonnegative, put
 C(S)=sum_(x in S)w_x + sum_(j) alpha_j sum_(x<y in S) v_(p_j)(y-x).
We optimize over subsets of cardinality k. The single-prime problem is exactly the variable part of Lagrange's formula, including multiplication by (p^u+g)^m rather than only u=1: change the linear weight -x to -u x and the associated constant accordingly.

**One prime.** Every cardinality has a nested optimal subset, and greedy addition of the leaf with least marginal cost produces optimal prefixes, even with arbitrary signed weights. Full lists can be constructed in O(n log n) merging operations on an n-label interval (plus the cost of the p-adic factorial weights). No min-plus convolution table is needed.

Proof: truncate the p-adic residue tree when each leaf is distinct. At every nonroot node v the cost of its occupancy j is alpha*binom(j,2). (A path of unary nodes can be charged in one operation by multiplying alpha by its length.) Define f_v(j) as the minimum cost on the subtree with j selected leaves, including the node cost. For a leaf f(0)=0, f(1)=w. By induction the child marginal lists are nondecreasing and each is realized by an ordered sequence of actual distinct leaves. The infimum-convolution of children at total j is the sum of the j smallest child marginals: merge the lists, respecting the order of tied entries from each child. Adding the node charge adds alpha*(j-1) to the j-th marginal, preserving monotonicity. Retain its leaf label. Induction gives one nested sequence at the root and proves that greedy choices minimize the next marginal (within each child, the next entry is its least available one). The root has no occupancy charge. The proof works for any hierarchy of nested partitions with nondecreasing marginal occupancy costs, not only binomial pair energies.

For a consecutive interval of n labels, the depth before singleton leaves is at most ceil(log_p n). Merge sorted lists at every node using a heap of at most min(p,n) entries, O(n log min(p,n)) at each level, hence O(n log n) total arithmetic comparisons (for p>=n just one merge). Arbitrary nonconsecutive labels have a compressed tree with lengths that preserve all pair costs; the interval bound is the one needed for the jet problem. For Lagrange's n<=jet length, this replaces the O(n k^2 (1+log_p n)) convolution bound by O(n log n) after weights. At fixed minor size, it returns an actual minimizing Ferrers shape, not just its valuation, plus all subset cardinalities for that same tree.

**Two primes.** The corresponding shared-subset optimization has a polynomial min-cost integral flow formulation, but nested optimizers may fail. Direct the first residue tree from its root down to its leaves, and the second up from its leaves to its root. Connect each label's first leaf to its second leaf with a capacity-one arc of cost w_x. In each tree a node occupancy is edge flow. Replace a capacitated convex-cost node edge by parallel unit-capacity arcs with the successive marginal costs. Send k units from first root to second root. Integral flow selects exactly k labels; disjoint first-to-second label edges are the unique bridge. Conversely any k-subset routes this flow, with minimum penalty realized by the cheapest j copies on each node edge. Thus minimum-cost flow and shared selection have the same optimum. Two places can be glued by retaining their named common labels, not by separately minimizing each. The same construction handles arbitrary convex occupancy charges in two hierarchies.

For a concrete failure of nesting, take labels 0,4,9, primes 2 and 3, unit coefficients, leaf weights (0,1,1). The unique best singleton is 0. Pairs including 0 have cost 3, because v_2(4)=2 and v_3(9)=2, while {4,9} has cost 2. Thus the one-step greedy rule does not even preserve the best singleton when a second prime is introduced.

**Three primes.** With an arbitrary supplied set of labels, the question whether there is a k-subset of zero cost becomes NP-complete (variable primes; unit pair coefficients and all leaf weights zero suffice). Reduce three-dimensional matching on three vertex shores to it: pick distinct primes exceeding the respective shore sizes, label each shore injectively modulo its prime, encode every hyperedge by the CRT integer with those three residues. Distinct edges give distinct labels. A subset has zero cost iff no two edges share a residue in *any* shore, i.e. precisely when the hyperedges are a matching. The CRT integers and primes have polynomial bit size and can be constructed in polynomial time by selecting primes in polynomial-size intervals (Bertrand's postulate suffices, trial division is polynomial in the input shore size). The zero test is itself polynomial. This threshold is about arbitrary marked sets, not the special consecutive interval and highly structured weights of BSD. It is also the precise 2->3 transition from ordinary graph flow to three-partite hypergraph incidence for residue-chart compatibility.

## Three archived links

* [Ostrowski/Zeckendorf canonical greedy](https://github.com/eliottcassidy2000/math/commit/61d507d4d28b2d03b9aa93b1b8ac8f1095caec39): one hierarchy has a canonical greedy nested address. The result supplies the exact marginal recursion, without assuming every optimum of different charts is compatible.
* [Bundled Witt-clock three-dimensional matching](https://github.com/eliottcassidy2000/math/commit/8c3b7faca81ae55f187351200b55b8b2981565f4): the CRT reduction here is the valuation-energy incarnation of the same hypergraph obstruction; the two-chart graph flow is its exact tractable predecessor.
* [Divisor zero-board marked columns](https://github.com/eliottcassidy2000/math/commit/6f13d1fb9b890e3cdd1a7ca277d3f675f0461591): retaining named columns makes diagonal compatibility a literal routing problem. [Mac Lane marked tournament associators](https://github.com/eliottcassidy2000/math/commit/59c1381527ac1a07041fa374b896c88f038ee2f0): independently coherent local sorting does not imply the same optimal choice after gluing. Here two trees admit a common route, but three arbitrary trees encode a hypergraph.

## Replay

The following check compares greedy prefixes with full subset enumeration in 3,600 deterministic random weighted cases.

```js
const val=(p,n)=>{let v=0;while(n%p==0){v++;n/=p}return v};
let seed=2718, rand=n=>((seed=(Math.imul(seed,1664525)+1013904223)>>>0)%n);
let tests=0;
for(let p of [2,3,5,7])for(let z=0;z<100;z++){
 let S=[];while(S.length<9){let a=rand(100);if(!S.includes(a))S.push(a)}
 let w=S.map(()=>rand(21)-10), A=[], cf=0;
 for(let k=1;k<=S.length;k++){
  let b=Array.from(S.keys()).filter(j=>!A.includes(j)).map(j=>[j,w[j]+A.reduce((v,i)=>v+val(p,Math.abs(S[i]-S[j])),0)]).sort((a,b)=>a[1]-b[1]||a[0]-b[0])[0];
  A.push(b[0]);cf+=b[1];let opt=Infinity;
  for(let mask=0;mask<(1<<S.length);mask++){
   let I=Array.from(S.keys()).filter(j=>mask>>j&1);if(I.length!==k)continue;
   let c=I.reduce((s,x,i)=>s+w[x]+I.slice(0,i).reduce((v,y)=>v+val(p,Math.abs(S[x]-S[y])),0),0);
   opt=Math.min(c,opt);
  }
  if(opt!==cf)throw Error("greedy mismatch");tests++;
 }
}
if(tests!==3600)throw Error("coverage");
```

The single-tree formula directly speeds the ordinary jet Smith calculation. The multiplace construction is an abstract common-witness model inspired by the absolute shtuka/gluing program; no assertion that the manuscript requires this optimization, or that this proves arithmetic descent, is made.
