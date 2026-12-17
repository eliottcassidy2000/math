# Veto partitions determine connected interactions; arbitrarily many ports synchronize

[Euler's distinct-veto estimate](https://github.com/eliottcassidy2000/math/blob/e7bb97a180131c7292782c0676b708f7bece7e79/research/gilbreath-wheel-all-order-interaction-decay.md) is the discrete-partition case. At a prime let a be the number of phases surviving the mandatory bank. For r named optional sites, let I be the alternating sum of log local singular-series quotients over subsets of the sites, with sign (−1)^(r−|S|). Assume the full set is admissible. The linear normalization cancels for r≥2.

- With an inactive site, I=0 by pairing subsets differing in that site.
- Otherwise let g be the number of distinct active veto phases. Then **I=(−1)^(r−g) Δ^g f(0)**, where f(t)=log(1−t/a), Δ the unit forward difference. In particular its exact sign is (−1)^(r−g+1), independent of the positive block sizes. Its magnitude lies between (g−1)!/a^g and (g−1)!/(a−g)^g. Thus a collision lowers the decay order from the count of labels to the count of actual veto classes. A triple split 2+1 has positive order-a^−2 contribution; a triple sharing one veto has negative order-a^−1 contribution.

**Proof.** Group subset terms by the occupied veto blocks. In a block of size b, the sum of (−1)^|U| over nonempty selections is −1, irrespective of b. Hence every subset of the g blocks contributes sign (−1)^(r−|T|), with value f(|T|). The derivative f^(g)(t)=−(g−1)!/(a−t)^g, integrated over the g-dimensional unit cube by repeated fundamental theorem of calculus, proves the sign and bounds. This identifies the exact effect of partial collisions missing from the two extreme cases.

## Any fixed number of synchronized boosts on one bridge

Extend the [two-port family](https://github.com/eliottcassidy2000/math/blob/f3734e54f861117791423861a91f87e2888d1065/research/gauss-gilbreath-synchronized-two-port-boost-bounded-interaction.md). For k≥2 take C=2^e>k+22 and q=2^s≥16. The marked half-gap windows are still (1,2,q+6,6,8) and (1,2,6,q+6,8), so their valuations agree and their first positive drops differ. The first starts at 0 and ends at q+23. Start the second at q+C+1. Add k−1 required guard sites at −1,…,−(k−1), all before the first window. Together with 0 these are the k anchors. The k optional bridge sites are q+C−i, 0≤i<k, each strictly between the two windows. Translate the whole tape if nonnegative offsets are wanted. Multiply physical offsets by twice the odd primorial through 2k+11; 2k+11 is the total number of mandatory and optional sites. In other words these formulas describe half-offsets before odd scaling, and physical offsets are twice the scaled half-offsets. All ports are inactive at small primes, distinct modulo every prime above the cutoff, and the whole tape is admissible.

Use the [collision class with ord_p(2)=8b_p, b_p odd](https://github.com/eliottcassidy2000/math/blob/0745aa2a872758f534d4da12be9681e4ae4c4a7a/research/gilbreath-optional-bridge-unbounded-singular-series-boost.md). For any finite packet choose odd L divisible by all its b_p and set s=e+4L; q+C≡0 throughout the packet. All k ports collide simultaneously with their respective anchor and receive the same unbounded Euler-factor boost. The noncollision local factors of each single-site ratio have a uniform positive product lower bound: past the fixed small-prime cutoff they are at least 1−m/((p−1)(p−m)), where m=k+11 is the size of the mandatory bank. This gives unbounded growth of every marginal on a common subsequence. In contrast the interaction of any subset of r≥2 ports is bounded and nonpositive in the logarithm. Its tail beyond P has size O(P^(1−r)) uniformly in s, since above the cutoff a≥p−m and no two active vetoes coincide. Möbius inversion reassembles any joint quotient from its one-site ratios and finitely many bounded interaction terms; hence every nonempty joint quotient grows along the same subsequence.

This is a local-density result for constructed admissible patterns, not a prime-occurrence result. The leading prime-2 boundary is not involved.

```js
for(let m=2;m<=6;m++)for(let code=0;code<4**m;code++){
let labels=Array.from({length:m},(_,i)=>(code>>(2*i))&3), a=9n, N=1n,D=1n;
const size=x=>{let c=0;for(;x;x&=x-1)c++;return c};
for(let S=0;S<(1<<m);S++){
let k=new Set(labels.filter((x,i)=>x!==0&&(S>>i&1))).size;
if((m-size(S))%2)D*=a-BigInt(k);else N*=a-BigInt(k);
}
let U=1n,V=1n;
if(!labels.includes(0)){
const g=new Set(labels).size;for(let T=0;T<(1<<g);T++){
const z=a-BigInt(size(T));if((m-size(T))%2)V*=z;else U*=z;
}}
if(N*V!==D*U)throw Error([m,labels]);
}
```
