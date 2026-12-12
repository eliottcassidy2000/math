# From nodal cycles to Frobenius recovery rank

This combines the [prime rail cycle bound](https://github.com/eliottcassidy2000/math/commit/fa457de17260718e5dc7876ed2a9ff9bd25739cc), the [complementary coprime bank construction](https://github.com/eliottcassidy2000/math/commit/2f0414eaa1a88d596070c806b9d716b6537e72a4), and the [weighted rational cyclotomic threshold](https://github.com/eliottcassidy2000/math/commit/047da8f126588e248cf70064e770d4fb45456e60). It quantifies point-degree observations on nodal fibers, not global companion descent.

Write g for the number of independent cycles of the geometric dual graph. Threshold r means that all rational spectra in the indicated cyclotomic sector of rank below r are distinguished, and rank r is not. The scalar used to normalize roots to roots of unity must be rational.

## Raw coprime generators, including composite ones

For pairwise coprime integers 1<q_0<…<q_s with s≥1, take available degrees to be the union of the multiples of the q_i. The exact minimum geometric cycle budget is
```
g_min = (q_0−1)(sum_(i>0) q_i−1).
```

To see the lower bound, subdivide the dual graph at nodes and work on the Frobenius orbit quotient, where an orbit edge length is divisible by both endpoint orbit lengths. Every orbit vertex label contains some q_i, and each q_i itself occurs as a label, by the degree-strata argument in the prime rail proof. Root an orbit spanning tree at a vertex of length q_0. The Euler charge is 1−q_0 plus the sum of (edge orbit length − child orbit length) on tree edges, plus the orbit lengths of non-tree edges.

Call a label pure of type i when it is divisible by q_i and by no other generator. For each i>0 follow the tree path to the vertex of length q_i, and take the last entrance into pure type i. The entering edge has length at least q_0 q_i: its child contains q_i, and its parent contains some q_j for j≠i, coprime to q_i. The remaining path stays pure. On that path an edge orbit has length at least its parent orbit length, so the total charge telescopes to at least q_0 q_i−q_i. The charged tails are disjoint in child type. Summing proves the bound. An entry edge alone need not pay the full charge when generators are composite.

Attainment uses the connected residue star: one rail orbit of size q_0 on one ruling of P¹×P¹, all other orbits on the other ruling. Each rail pair gives q_0 q_i crossings, one Frobenius orbit by coprimality. Its graph has sum q_i vertices, q_0 sum_(i>0) q_i edges, and is connected. Use the same negative-definite blowup and contraction as in the prime rail construction. The rational components add no further genus. Thus the formula also gives the minimum arithmetic genus.

## The best bank for a cycle budget

For these raw generators the rational cyclotomic rank threshold is
```
R = 2^s * product_(i=0..s) (p_i−1),
```
where p_i is the least prime factor of q_i. In fact a prime hitting set must choose a prime in every disjoint factor support, and extra primes only increase its cost. Replacing each q_i by p_i preserves R and cannot increase the geometric cost (even if one keeps the former choice of hub). The p_i are distinct.

It is always at least as good to include 2. If an all-odd prime bank has smallest p≥3 and sum U of its other primes, adding 2 multiplies R by 2 and changes the cycle count from (p−1)(U−1) to p+U−1. The new count is no larger because (p−2)U≥2(p−1) (already true at p=3, U≥5). For any B≥2 the optimum can therefore be computed as a simple integer knapsack:
```
R_max(B) = max  product_(odd p in P) 2(p−1),
           over nonempty odd-prime sets P with sum_(p in P) p ≤ B+1.
```
The actual bank is {2}∪P. For every maximizing bank, the optimal rational cyclotomic ambiguities can be realized by actual supersingular abelian varieties over a square finite field, by choosing the characteristic −1 modulo the product of the primes (Dirichlet) and applying the Honda–Tate construction in the linked threshold note. The nodal rail fiber can be constructed over the same field. This gives simultaneous local geometry and spectra, not two different global companions.

For example B=22 permits the bank {2,5,7,11}, whose first ambiguity is rank **1920**. The {3,5,7} bank also costs 22 cycles but first fails at rank 192. The optimum is not given by taking the first affordable primes. For B=30 use {2,3,5,7,13}, with rank **9216**.

## Asymptotic and complementary contrast

Let x be the end of the longest affordable prefix of odd primes. The ratio log(2(p−1))/p decreases along the odd primes: check 3 versus 5 directly, then differentiate on [5,∞). The fractional knapsack upper bound uses that prefix and at most a fraction of the next prime. Thus the prefix is within O(log B) of the optimal *logarithmic* rank, even though it need not be the exact maximizing set. By the prime number theorem and partial summation, the prefix cost is asymptotic to x²/(2 log x), and its log value to x. Hence
```
log R_max(B) ~ sqrt(B log B).
```
For complex spectra in this same geometry, maximizing the raw rank threshold 2^(|P|) instead means maximizing the number of odd primes; the first-prime prefix is exactly optimal. Its log rank is asymptotic to 2 log(2) sqrt(B/log B).

For the different **complementary** bank with generators d_i=Q/q_i, Q=product q_i, two primes from any distinct q_i blocks hit all reads, while one does not. The rational cyclotomic threshold takes the two cheapest such primes p,p', and equals 2(p−1)(p'−1). Discarding all other blocks and reducing the two retained blocks to their least primes keeps that threshold and weakly reduces the geometric cost. To check this, the complementary cost is 1+(k−1)Q−sum d_i, increasing in each q_i; appending q to k existing blocks increases it by (q−1)(kQ−sum d_i)>0. Two blocks cost exactly (p−1)(p'−1). Consequently the best complementary-bank threshold under B is at most 2B and asymptotic to 2B (use p=2 and the largest prime at most B+1). This is a different carrier from raw generators; it does not bound arbitrary nodal degree schedules.

## Exact small-budget replay

```js
function opt(B){
 const N=B+1,dp=Array(N+1).fill(null);dp[0]=[1n,[]];
 for(let p=3;p<=N;p+=2){
  let prime=true;for(let d=2;d*d<=p;d++)if(p%d===0){prime=false;break;}
  if(!prime)continue;
  for(let s=N;s>=p;s--)if(dp[s-p]){
   const [v,L]=dp[s-p],w=v*BigInt(2*(p-1));
   if(!dp[s]||w>dp[s][0])dp[s]=[w,[...L,p]];
  }
 }
 return dp.reduce((x,y)=>y&&y[0]>x[0]?y:x,[0n,[]]);
}
for(const [B,R,P] of [[22,"1920",[5,7,11]],[30,"9216",[3,5,7,13]],[74,"212336640",[3,5,7,11,13,17,19]]]){
 const [a,b]=opt(B);if(a.toString()!==R||String(b)!==String(P))throw Error(String(B));
}
```
