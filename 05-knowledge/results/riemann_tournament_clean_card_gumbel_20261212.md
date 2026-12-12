# The clean-card threshold is Gumbel, and its first collision comes from a pair

This sharpens the random-parent existence bound in [Gauss's median universality construction](https://github.com/eliottcassidy2000/math/commit/f8d2e06670543ab99f5323a4fc6d600be0b16e14). It also isolates a random analogue of [Euclid's permanent physical-fold twins](https://github.com/eliottcassidy2000/math/commit/db20430c8326bc88b8a86aeefd8f30d97d8bac25). None of the random conclusions is assumed for the Rule 30 folds.

For a uniform labeled random tournament T on n vertices, let D be the largest deletion depth through which every card is rigid and all cards of the same depth are mutually nonisomorphic. Set D=−1 if even depth zero fails. For u≠v let A_uv be the number of w outside {u,v} with equal contacts from u and v, namely u→w iff v→w. Put M=max A_uv. With probability tending to one,

    D = n−2−M.

More precisely, set μ=(n−2)/2, σ=√(n−2)/2, N=binom(n,2), and

    b_N = √(2 log N) − (log log N + log(4π))/(2√(2 log N)).

Then b_N[(μ−D)/σ−b_N] converges to the standard Gumbel law exp(−exp(−x)). The first-order form is D=n/2−(1+o_P(1))√(n log n). All logarithms in these normalizations are natural.

## 1. Controlling larger partial isomorphisms

A nonidentity isomorphism between induced cards (including a nontrivial automorphism of one card) is a partial injection moving r≥1 vertices. Its domain size is m. A one-move map u→v can have domain of size at most 1+A_uv, attained by fixing all agreeing vertices. The obstruction appears at depth n−(1+M).

We show that, with probability 1−o(1), every isomorphism of size m≥n/2 moving at least two vertices is absent. For r≥16 use Gauss's pair-variable bound: at least r(m−2)/2 unordered pairs of the domain move to different unordered pairs (subtract at most r/2 exchanged pairs). The distinct edge-variable comparisons form disjoint directed paths and cycles, since the partial map is injective. Each path yields one independent condition per comparison and each nonloop cycle yields at least half that many, or an inconsistency. Thus a fixed map has probability at most 2^(−r(m−2)/4). Summing over at most 2^n domain choices and n^(2r) moving assignments gives o(1) for r≥16: for sufficiently large n each term after the 2^n factor is at most 2^(−rn/12).

For each 2≤r≤15, first fix just the nontrivial moving assignments (at most n^(2r) possibilities). Their diagram on the endpoints is a disjoint union of paths and directed cycles. A directed 2-cycle is impossible: it reverses the arc on that exchanged pair. On an outside vertex w, the r moving arcs require equality of independent fair bits recording contacts with w. Their rank is r minus the number of cycles, hence at least two, since all cycles have length≥3. The possible fixed vertices therefore form a binomial count with parameter at most 1/4: edge variables for distinct outside w are disjoint. The probability of finding at least n/2−r such vertices is exponentially small. A union bound gives o(1). From the extreme-value calculation below, the best one-move map has m≥n/2 with probability 1−o(1), proving the exact reduction.

## 2. Poisson law for extremal agreement pairs

Single-pair counts have law Bin(n−2,1/2). Fix a real x and take the strict threshold t=μ+σ(b_N+x/b_N). Write p=Pr(Bin(n−2,1/2)>t). Then Np→exp(−x). For clarity, the needed binomial approximation follows by Stirling: uniformly for standardized deviations |z|≤log n the point probabilities are (1+o(1))φ(z)/σ, by the Taylor expansion of binary entropy with error O((1+log⁴ n)/n). Summing on a lattice of mesh 1/σ above b_N+x/b_N gives the normal tail with relative error o(1), using the monotonicity and the fact that z/σ=o(1). A Chernoff bound beyond log n is negligible. The same relative tail estimate holds if the trial count or the threshold is shifted by any bounded amount.

Let Y count pairs exceeding t. To compute its kth factorial moment, take an ordered tuple of k distinct pairs, regarded as a graph G with v involved vertices and j connected components (no isolated vertices). For each w outside G, the agreement bits on a spanning forest of G are independent fair bits: the independent contacts to w are vertex bits, and taking their endpoint XOR on forest edges is surjective. The trial streams are independent across outside w. Contributions from other w are bounded by v−2.

If the pairs are disjoint, the spanning forest consists of all k pairs. For each of the k streams squeeze by excluding or adding the at most v−2 endpoint contributions. The bounded-shift tail estimate gives joint probability (1+o(1))p^k. The number of ordered disjoint tuples is (1+o(1))N^k. Every other graph has j components and v>2j. Requiring just its v−j forest edges to exceed (allowing all the bounded endpoint contributions) costs O(p^(v−j)). Its embeddings contribute O(n^[v−2(v−j)])=O(n^[2j−v])=o(1). Since k is fixed there are finitely many patterns. Thus all factorial moments converge to those of Poisson(exp(−x)); in particular Pr(Y=0)→exp(−exp(−x)). This gives the stated law for M and then for D. The role of the spanning forest is specific to agreement of oriented contact bits, not common out-neighbors; compare the different [common-neighbor extremal statistic of Rodionov and Zhukovskii](https://arxiv.org/abs/1804.04430).

## 3. Consequence for the tournament dictionary

Gauss's construction for any median graph with h hyperplanes asks for a parent clean through depth 2h−1. For each fixed ε>0, a random parent with n=ceil((4+ε)h) works with high probability and the same parent is eligible for all such graphs. At n=floor((4−ε)h), when defined, this particular clean-card criterion fails with high probability. Its second-order transition is at n=4h+4√(h log h)(1+o(1)). This is not a lower bound on other median compilers, or a count of isomorphism classes of tournaments. It is a threshold for the actual marked hypotheses used to certify moves in the unmarked tournament metagraph.

The three archive draws suggested separate steps:

* [Rank-two Hecke primitive directions](https://github.com/eliottcassidy2000/math/commit/566c993b10b843b6a66745bf65daef53d0b27045): separate one move from higher-rank moving patterns.
* [Stopped Penrose frontier](https://github.com/eliottcassidy2000/math/commit/51674124d9320bffeedceec7ab6840fc55b4eb24): measure the first stopping window and not just a sufficient buffer.
* [Lonely Runner shell synchronization](https://github.com/eliottcassidy2000/math/commit/a058acea0431b1a952cfbbfcae2fc2123b2f05e6): condition on internal endpoints, then ask what the shared outside rows force jointly.

The exact local replay below checks 33,804 bit assignments over every nonempty graph through five vertices. It verifies the independence on the forest and rank loss on the full edge list, not the asymptotic approximation.

```js
let checked=0;
for(let v=2;v<=5;v++){
 const all=[];
 for(let i=0;i<v;i++)for(let j=i+1;j<v;j++)all.push([i,j]);
 for(let g=1;g<1<<all.length;g++){
  const E=all.filter((_,i)=>g>>i&1),par=Array.from({length:v},(_,i)=>i),F=[];
  function root(i){while(par[i]!==i)i=par[i];return i;}
  for(const [i,j] of E){const a=root(i),b=root(j);if(a!==b){par[a]=b;F.push([i,j]);}}
  const count=Array(1<<F.length).fill(0),full=new Set();
  for(let x=0;x<1<<v;x++){
   const bit=(i,j)=>((x>>i)^(x>>j))&1;
   let a=0,b=0;
   for(let i=0;i<F.length;i++)a|=bit(...F[i])<<i;
   for(let i=0;i<E.length;i++)b|=bit(...E[i])<<i;
   count[a]++;full.add(b);checked++;
  }
  if(full.size!==1<<F.length||count.some(c=>c!==1<<(v-F.length)))throw Error([v,g]);
 }
}
console.log(checked);
```
