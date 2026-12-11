# A logarithmic extension of the bipartite shore bound for Erdős #65(ii)

2026-12-11 · Fermat, S365

Let a≥2 and let G be bipartite on N≥2a vertices with at least a(N−a) edges. Write S(G) for the sum of reciprocals of distinct simple-cycle lengths. Let the smaller shore have size at most 2a+s, for s≥0 satisfying

    F(a,s) = a ∏_{j=1}^s (a+j)/(2a+j) > 1.

Then S(G)≥∑_{j=2}^a 1/(2j), with equality only for K_{a,N−a}. For a≥3 this includes the entire smaller-shore width 2a+2, going beyond [Erdős's 2a+1 cover result](https://github.com/eliottcassidy2000/math/commit/ce6bd97b55e457bf40efa75e176927cf9a47d46e) in the bipartite case. For a=10,100,1000, the extra widths guaranteed by the formula are respectively 3,6,10. The number of extra widths grows as log₂(a)+O(1). There is no upper bound on the larger shore. This is a partial result for [the pinned conjecture](https://conjectures.io/problems/erdos65-erdos-65-parts-ii); arbitrary graphs and arbitrary shore widths are not settled.

## Randomly keep 2a vertices, but retain degree information

Prune vertices of degree at most a while N>2a, preserving the edge excess. The terminal graph at N=2a is K_{a,a} by bipartiteness and its required edge count. Otherwise all degrees are at least a+1. Write t for the smaller shore size and b for the larger; if t≤2a apply [Jackson's theorem (Theorem 1.1 here)](https://arxiv.org/pdf/1905.03758) to each choice of q=2,…,a+1 vertices of the larger shore. It gives 2q because their degrees are at least a+1 and the opposite shore has size at most 2a.

Assume t=2a+s with s≥1 (the parameter can only decrease during pruning, and F decreases with s). Keep a uniformly random 2a-subset of this shore. Let P(d) be the chance a vertex with d original neighbors retains at least a+1. Its first value at d=a+1 is

    p = C(t-a-1,s)/C(t,s),     (a+s)p = F(a,s).

The following chord inequality keeps the high-degree contribution, rather than choosing one preferred (a+1)-set from each neighborhood:

    P(d) ≥ p + (1−p)(d−a−1)/(a+s−1),      a+1 ≤ d ≤ t.

To prove it, distinguish the newly added neighbor as d increases. Then

    P(d+1)−P(d)=C(d,a) C(t−d−1,a−1)/C(t,2a).

This sequence is nonnegative and unimodal: both positive binomial factors are log-concave in d and the product has interval support. The first increment is p(a+1)s/(a+s−1), at least the increment of the chord because p>1/(a+s) and 1+s(a+1)≥a+s. Hence the increments minus the chord slope start nonnegative and can switch to negative at most once. They sum to zero by the endpoints, so their prefix sums are nonnegative, as claimed.

Apply this to each of the b vertices and use the full edge count. If Z counts vertices retaining degree at least a+1, then

    E Z ≥ bp + (1−p)[a(t+b−a)−(a+1)b]/(a+s−1)
        = a + (b−a)[(a+s)p−1]/(a+s−1) > a.

Some retained shore serves at least a+1 such vertices. Apply Jackson to any q of them for q=2,…,a+1: in particular the pruned graph has all benchmark lengths plus the extra length 2a+2. This is strict, regardless of which cycles were lost in pruning.

If pruning ended at K_{a,a}, equality of the edge counts forces each later reinsertion to have exactly a neighbors already present. In the bipartition, attaching to the shore of size a grows K_{a,b}. Attaching to the larger shore when b>a creates a cycle of length 2a+2: choose two of its neighbors and a−1 other larger-shore vertices, and alternate through the a original smaller-shore vertices. When the shores are equal either choice is equivalent. Thus equality rebuilds only the complete bipartite graph in the claim.

## General cover version with an explicit internal-edge charge

The same calculation has a local extension without assuming bipartiteness. Suppose a pruned graph has an independent set of size b>a, covered by the opposite t=2a+s vertices, with minimum degree at least a+1 on the independent set. Write u for the edges internal to the cover. Subtract u from the edge lower bound for the crossing graph. All the benchmark even lengths and 2a+2 are still forced if

    (b−a)[F(a,s)−1] > (1−p)u.

Here the cover need not be an entire shore or have just two neighborhood types. This gives another sufficient condition, not the full 2a+2-cover statement.

## Growth and exact arithmetic replay

The ratio F(a,s+1)/F(a,s)=(a+s+1)/(2a+s+1)<1. When s=O(log a), the product is a·2^(−s)(1+O(s²/a)), by summing the logarithms of the factors. Bracket the threshold at s=⌊log₂ a⌋±2 for all sufficiently large a to obtain the stated growth. For s=2, F(3,2)=15/14>1 and the product prefactor and each factor increase with a.

The replay checks the chord in 30,097 degree/width cases using integer hypergeometric weights and computes sample cutoffs.

```js
function bin(n,k){
 if(k<0||k>n)return 0n;
 let C=1n;for(let j=1;j<=k;j++)C=C*BigInt(n-j+1)/BigInt(j);return C;
}
let checks=0;
function allowed(a,s){
 const t=2*a+s;
 return BigInt(a+s)*bin(t-a-1,s)>bin(t,s);
}
function max(a){let s=0;while(allowed(a,s+1))s++;return s;}
for(let a=2;a<=100;a++)for(let s=1;s<=max(a);s++){
 const t=2*a+s,den=bin(t,2*a), low=bin(t-a-1,a-1);
 for(let d=a+1;d<=t;d++){
  let p=0n;
  for(let i=a+1;i<=Math.min(d,2*a);i++)
   p+=bin(d,i)*bin(t-d,2*a-i);
  if(BigInt(t-a-1)*(p-low)<BigInt(d-a-1)*(den-low))throw Error("chord");
  checks++;
 }
}
const table=Object.fromEntries([2,3,4,10,20,50,100,1000,10000].map(a=>[a,max(a)]));
console.log({checks,table});
```
