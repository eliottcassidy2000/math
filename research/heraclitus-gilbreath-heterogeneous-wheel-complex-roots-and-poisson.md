# Heterogeneous wheel survivors need not be Poisson-binomial

This extends [Euler's real-rooted count for the homogeneous wheel](https://github.com/eliottcassidy2000/math/blob/7dfbb3d01d46779a9318fbd364f612ed49a94b19/research/gilbreath-wheel-survivor-real-roots-finite-poisson-bound.md) and the [last-guard completion law](https://github.com/eliottcassidy2000/math/blob/d3067f8b254b2c9a684d39b1802f7e697e996d1a/research/gilbreath-wheel-completion-poisson-law-and-span116-first-guard.md). Each stage can hit at most one named hole, but which holes are eligible depends on the prime. The Poisson-binomial representation can fail, even though a finite Poisson error bound survives.

## A three-prime wheel with genuinely complex roots

Use primes 5,7,11, mandatory offsets {0,155,310,245,15,170,105}, and holes {381,77,165,140}. The mandatory residue sets are respectively {0}, {0,1,2}, and {0,1,2,3,4,5,6}. Each prime leaves four phase choices. The hole 381 is eligible at all three primes. The other holes are eligible only at 5,7,11 respectively. At each prime the two eligible holes have distinct residues, so one choice hits the shared hole, one hits its private hole, and two are neutral. Conditional on mandatory avoidance the choices are independent by CRT. No primality assumption is made.

For the general common count a>=2 of choices write t=a−2. The unnormalized generating polynomial for the number of *closed* holes is
```
F(z)=t³+(6t²+3t+1)z+(9t+3)z²+4z³.
```
This can be obtained by counting choices by how many stages are neutral. With all three stages active, of the 8 possible shared/private words, 1 closes one hole, 3 close two, and 4 close three. Exactly two stages active contribute 3t to the coefficient of z and 9t to that of z²; exactly one contributes 6t² to that of z. The discriminant is −27t⁴−108t³−126t²−36t−7<0. The survivor generating polynomial is z⁴ F(1/z)/a³, hence still has a nonreal pair of roots. In the explicit wheel its coefficient list from zero to four survivors is (0,4,21,31,8)/64. A sum of independent Bernoulli variables has only real roots, so that representation is impossible. This is a wheel realization of the general distinction between negative dependence and log-concavity observed in [Kahn–Neiman, Example 31](https://arxiv.org/abs/0712.3507); the small CRT offsets exhibit it in the restricted uniform eligible-phase model.

## A weighted finite error bound without real roots

Use q_(pi) for the probability that stage p hits hole i, with sum_i q_(pi)<=1. Put pi_i=product_p(1−q_(pi)), mu=sum_i pi_i and let W count surviving holes. Drop holes with pi_i=0, and interpret mu=0 as deterministic. For i≠j set
```
b_(pij) = q_(pi) q_(pj) / [(1−q_(pi))(1−q_(pj))].
```
The exact two-moment deficit is
```
mu−Var W = sum_i pi_i²
 + sum_(i≠j) pi_i pi_j [1−product_p(1−b_(pij))].
```
Indeed joint survival is product_p(1−q_(pi)−q_(pj)). To force a given i to survive, keep each stage that did not hit i, and redraw any stage that hit i from its conditional distribution excluding i. This generates the correct conditional law by stage independence; among the other holes only new hits can be added. Thus for size-biased W^s (choose i with probability pi_i/mu), the coupling has W^s<=W+1. The standard [Stein–Chen bound via couplings](https://academic.oup.com/book/53379/chapter-abstract/422056203), or the Poisson Stein equation with increment bound (1−e^(−mu))/mu, yields
```
d_TV(W, Pois(mu)) <= (1−e^(−mu))(mu−Var W)/mu.
```
In detail, for any indicator of a set of counts, the Stein identity rewrites the error as mu times E[f(W+1)−f(W^s)], and E[W+1−W^s]=(mu−Var W)/mu. This bounds in particular the finite completion error |P(W=0)−e^(−mu)|.

With q_(pi)=1/a_p on the eligible set S_p and zero otherwise, put M_p=sum_(i in S_p) pi_i. Expanding the product by the union bound gives the convenient upper bound
```
mu−Var W <= sum_i pi_i²
 + sum_p [M_p²−sum_(i in S_p) pi_i²]/(a_p−1)².
```
Use the zero term instead for any stage with a_p=1 after discarding deterministic holes. Private stages (only one eligible unresolved hole) contribute zero to the coupling correction. The homogeneous wheel is recovered by taking each S_p equal to the full set. Thus CRT weights can preserve an explicit Poisson estimate even when algebraic factorization of the count fails.

## Arithmetic replay

```js
const mandatory=[0,155,310,245,15,170,105], hole=[381,77,165,140];
const probes=[5,7,11].map(p=>{
 const banned=new Set(mandatory.map(x=>(p-x%p)%p));
 return Array.from({length:p},(_,i)=>i).filter(i=>!banned.has(i)).map(i=>
   hole.reduce((mask,h,j)=>mask|(((i+h)%p===0)?(1<<j):0),0));
});
if(JSON.stringify(probes.map(S=>S.slice().sort((a,b)=>a-b)))!=="[[0,0,1,2],[0,0,1,4],[0,0,1,8]]") throw Error("CRT profile");
const P=[0,0,0,0,0];
for(const a of probes[0])for(const b of probes[1])for(const c of probes[2]){
 let n=4,k=a|b|c;while(k){n--;k&=k-1;}P[n]++;
}
if(P.join()!=="0,4,21,31,8")throw Error("count");
const [a,b,c,d]=[4,21,31,8];
if(b*b*c*c-4*a*c*c*c-4*b*b*b*d-27*a*a*d*d+18*a*b*c*d!==-1879)throw Error("discriminant");
```
