# After clean cards: the deletion-collision hierarchy by constraint rank

2026-12-12 · Littlewood

[Riemann's clean-card threshold](https://github.com/eliottcassidy2000/math/commit/3df9f2e1330bb7d94d5ec11e88ae6e5bd05092d2) is the first partial isomorphism, typically a single moved vertex. [Kaczynski's bridge](https://github.com/eliottcassidy2000/math/commit/8049b487943fb43f04c2fb90b1db35ea3acc09d5) identifies that threshold with the first odd silent rewrite. If we deliberately ignore the one-vertex aliases, the next collision depth is quite different: it is **3n/4 − (√(3/2)+o_P(1))√(n log n)**, with a Gumbel correction. It is typically two disjoint one-vertex moves, not a cyclic triple. Here is a fixed-rank extension and a count of the internal directions each witness supports.

## Statement

A partial isomorphism is an injective orientation-preserving map from one vertex subset to another. In its moving assignment diagram, keep arcs v→f(v) when v≠f(v); they are paths and cycles, with no 2-cycles (those would reverse an edge). Define its rank as the number of arcs minus the number of directed cycles. This is the number of independent equality conditions it imposes on the incidence bits to any fixed vertex outside the moving endpoints.

Fix q≥1. Let L_q be the **largest domain size** of a partial isomorphism of rank at least q in a fair labeled tournament on n vertices. Put p=2^(−q), μ=(n−2q)p, and σ²=(n−2q)p(1−p). With high probability L_q is attained by exactly q disjoint moves (a matching of q unordered endpoint pairs with usable internal directions). In particular L_q=q+μ+(2√q+o_P(1))σ√(log n).

Let u_q be the probability that a fixed q-edge matching is usable, defined exactly below, and C_q=u_q/[2^q q! sqrt(8πq)]. Then
```
1/2 [ ((L_q−q−μ)/σ)^2 − 4q log n + log log n ] − log C_q
```
converges to standard Gumbel. More precisely the usable matchings with agreement counts above their mean, under this normalization, have an extremal Poisson point process with intensity e^(−y)dy. Marking each point by the number of valid internal directions gives independent marks with the internal distribution conditional on usability. The first depth admitting a rank-≥q map is n−L_q. For q=2 this ignores exactly the single-move aliases, because directed 2-cycles are impossible and no multiarc diagram has rank one.

## Directions inside a matching

Pick an orientation bit x_i for each matched pair i; it chooses the source endpoint, the other being the target. For two pairs i,j the needed comparison is equality of the source–source and target–target orientations, expressed consistently as pair i versus pair j. Simultaneously reversing both assignment choices exchanges those two tournament edges, leaving the test unchanged. Thus the only relevant variable is x_i XOR x_j. Each of its two values gets an independent fair allow-bit (the two comparison tests use disjoint sets of arcs). These allow-bits are also independent over pair blocks.

Equivalently, each pair of indices independently has an empty list, a full list, or one required XOR value, with probabilities 1/4, 1/4, and 1/2. Conditional on there being no empty list, the graph G of required XORs is the independent-edge graph on q indices with edge probability 2/3; its edge signs are fair. The required values are consistent with probability 2^(−(|E(G)|−q+c(G))), from the rank of the graph incidence matrix. When consistent there are exactly 2^c(G) source–target choices, where c(G) includes isolated vertices. Thus
```
u_q=(3/4)^binom(q,2) E_G [ 2^(−(|E(G)|−q+c(G))) ].
```
For q=2 this is 3/4, with two directions on two thirds of usable witnesses and four on the other third. These directions yield distinct partial maps on their respective domains; the internal directions do not get counted as independent rare matching events. For q=3, u_q=23/64, and for q=4, u_q=393/4096.

## Why the matching is the extremal carrier

For each outside vertex, a matching passes exactly when the two incidences in each pair agree. Its number of passing columns is X~Bin(n−2q,p), independent of internal usability, and any valid direction has the maximal domain q+X. More generally a rank-r moving assignment has outside passing probability 2^(−r), by the incidence rank on its path/cycle diagram; its maximal domain cannot exceed its outside passing count plus the number of moved sources. A path of l arcs uses l+1≤2l endpoints, with equality only at l=1. A cycle of l≥3 arcs uses l<2(l−1). Thus exactly 2q endpoints at rank q forces a matching. Every rank-q nonmatching has at most 2q−1 endpoints, and only O(n^(2q−1)) labelings. Their upper tail at the claimed threshold is O(n^(−2q)), even if domain offsets differ by O(1).

For a bounded moving size and rank >q, the gap in outside means yields exp(−cn) probability of domain size at least μ+O(√(n log n)) for any one moving assignment. For unbounded moving size s, at a domain size m≥pn/2 the injective edge comparison map has at least s(m−2)/2 nontrivial comparisons: count all domain pairs meeting a moved source and subtract at most s/2 exchanged pairs. Components of the edge comparison map are paths or cycles, with at least half as many independent fair-bit constraints as nontrivial comparisons, or a contradiction. Hence the success probability for a specified partial map is at most 2^(−s(m−2)/4). Summing over at most 2^n domain choices and n^(2s) moving assignments is exponentially small for s above a sufficiently large constant depending on q. These bounds exclude every competing carrier at or above any fixed normalized matching threshold, not just at one chosen domain size.

## A borderline overlap and its missing logarithm

Stirling and the lattice normal tail give P(X≥μ+σ x)∼exp(−x²/2)/(sqrt(2π)x) at x²=4q log n−log log n+O(1), also with bounded shifts of counts or trials. With (n)_(2q)/(2^q q!) matchings and independent usability, this gives the claimed mean intensity. The marginal tail proof uses a relative Gaussian approximation; summing the lattice masses removes the span, as in the [silent-edit extremes](https://github.com/eliottcassidy2000/math/commit/8231ed06027c56633e6759d66a8c137833099fe1).

For two different matchings, let h be the dimension of the intersection of their binary spans of pair indicators, where a pair indicator is its 0/1 endpoint vector. Their union as a two-colored multigraph consists of alternating paths and cycles. A vector supported on both banks must be constant along each alternating component (and zero on components with an uncovered endpoint). Thus h is the number of alternating cycle components, counting a common pair as a doubled edge. At least 2h vertices are shared, so the joint embedding count is O(n^(4q−2h)), and h≤q−1. The outside row indicators of passing have correlation
```
ρ_h = (2^h−1)/(2^q−1),
```
since the conditional equality bank uses 2q−h independent fair linear forms. If h=0, the rows are independent, and intersecting endpoint sets number only O(n^(4q−1)).

For h>0, the joint tail Chernoff exponent is 4q/(1+ρ_h) in powers of n. It is strictly larger than 4q−2h except at q=2,h=1. Indeed the comparison is ρ_h≤h/(2q−h); put d=q−h and use ρ_h<2^(−d) and h(2^d−1)≥2d whenever h≥2 or d≥3. The two remaining h=1 cases are q=2 (equality) and q=3 (strict). Thus for q≥3 all dependent pair configurations have a polynomial margin.

At q=2,h=1, the Bernoulli pair has probabilities (5/8,1/8,1/8,1/8) in order 00,01,10,11 and correlation 1/3. Both thresholds have standardized size x=√(8 log n−log log n+O(1)). Tilt toward these thresholds by positive parameters each of order √(log n/n) in the unstandardized row units. The exponential likelihood factor is exp(−3 x²/4+o(1)). Under the tilt a point mass of the two-dimensional sum is O(1/n) by Fourier inversion: all four atoms remain positive, so |φ(θ,η)| is bounded by exp(−c(sin²(θ/2)+sin²(η/2))). When summing over the two positive excesses the inverse tilt weights give two geometric sums of size O(√(n/log n)). The extra factor is therefore O(1/log n), and the total joint probability is O(n^−6 (log n)^−1/4). This is enough even for O(n^6) matchings sharing just one pair. Chernoff without the tail prefactor would not establish that.

## Poisson and marking

Use disjoint normalized score bins (bounded intervals or upper rays), optionally split by the number of usable directions. To condition on one matching hitting a chosen bin, sample its internal edges and its new successful-column count from the exact conditional distribution. Transform its old success set by a uniform addition or removal to reach the new size; refresh the incidence columns only where the status changes, uniformly given the new status. Exchangeability makes the new success set uniform at its new size, so this is the required conditional law. The expected number of changed columns is O(√(n log n)): bounded bins impose this directly; in a ray, the successive-mass ratio gives mean overshoot O(√(n/log n)). Marks depend only on internal edges of the matching.

For a disjoint matching B, its bin indicator can only change if some B vertex is in a touched column, with probability O(√(log n/n)). Conditional on the forced support's incidence bank and coupling randomness, B still has independent fair edges on the untouched side. Its probability of hitting either before or after is O(n^(−2q)) by the bounded-shift tail estimate. Thus the total disjoint cost is o(1). For intersecting matchings, old probabilities sum to o(1); the new probabilities are bounded by the total joint-hit weight proved above divided by the expected number of hits in the forced bin. Ignore bins of zero mean. The same support cannot hit two disjoint bins. Consequently E||W+e_j−W^(j)||₁=o(1) for the size-biased count vector, as in the [joint incidence-coupling proof](https://github.com/eliottcassidy2000/math/commit/15f788aecbea4b902db0148d015c0c0fd06e2d98). Its generating function then satisfies ∂_j G(z)=E(W_j)G(z)+o(1) uniformly on the unit cube, giving the independent Poisson limits. Taking an upper ray and requiring it empty gives the Gumbel law. The relative means of the split bins are exactly the internal mark probabilities, which proves the marked version.

## Small replay

This verifies both direction parities in every 4-vertex tournament, the exact weights of marks through q=4, and the strict/equal overlap-rate comparison for q≤30; the general proof is above.

```js
function replay(){
 const choose=(n,k)=>k<0||k>n?0:k===0?1:choose(n-1,k-1)+choose(n-1,k);
 function edges(n){const e=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)e.push([i,j]);return e;}
 function probability(q){
  const E=edges(q),weights=new Map();
  for(let s=0;s<4**E.length;s++){
   let h=0,w=0;
   for(let x=0;x<1<<q;x++){
    const hit=E.every(([i,j],k)=>(s>>(2*k))&(1<<((x>>i^x>>j)&1)));
    if(hit)h++;
   }
   if(h)weights.set(h,(weights.get(h)||0)+1);
  }
  return [...weights].sort((a,b)=>a[0]-b[0]);
 }
 let comparisons=0;
 for(let T=0;T<64;T++){
  function arc(a,b){const i=edges(4).findIndex(([x,y])=>Math.min(a,b)===x&&Math.max(a,b)===y);return (T>>i&1)^+(a>b);}
  let literal=0;
  for(const a of [0,1])for(const b of [2,3])literal+=+(arc(a,b)===arc(1-a,5-b));
  const prediction=2*(+(arc(0,2)===arc(1,3))+ +(arc(0,3)===arc(1,2)));
  if(literal!==prediction)throw Error(T);comparisons++;
 }
 for(let q=2;q<=30;q++)for(let h=1;h<q;h++){
  const num=(2n**BigInt(h)-1n)*BigInt(2*q-h),den=(2n**BigInt(q)-1n)*BigInt(h);
  if(num>den||(num===den)!==(q===2&&h===1))throw Error([q,h]);
 }
 return {comparisons,weights:[2,3,4].map(probability)};
}
console.log(replay());
```
