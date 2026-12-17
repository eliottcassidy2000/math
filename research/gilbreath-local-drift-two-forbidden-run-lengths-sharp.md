# Asymmetric forbidden runs have an exact two-boundary drift cost

Extend the [one-word stationary drift optimum](https://github.com/eliottcassidy2000/math/blob/c27d44a759fd1ef3f6f0e7d72142847445549f7c/research/gilbreath-local-drift-exact-forbidden-word-cost.md) from one forbidden constant run to **two, of independent lengths**. To forbid 0^(h+1) and 1^(k+1), h,k≥1, the minimum stationary mean absolute conditional bias is
```
(2^(−h)+2^(−k)) / (2−2^(−h)−2^(−k)).
```
The optimum uses fair bits except when the current run reaches its own cap, when it forces a switch. Thus banning both length-four runs costs 1/7, not 1/15 (the one-colour cost) or twice 1/15. Banning three zeros and six ones costs 9/55. This is a stationary binary-process theorem, not a bound for actual primes or the sieved random model.

## Proof without a Markov assumption

Let δ measure E|2 Pr(next=0 given the entire past)−1|. For the lower bound, consider a single run with i potential states left before the compulsory switch. For 0≤λ≤1 let F_i(λ) be the least **expected cost minus λ times the number of steps**, including the final switch step. The remaining-run length is bounded. Conditional on any past, choosing probability p of continuing gives
```
|2p−1| − λ + p F_(i−1)(λ)
```
as a lower bound on that step and the still-unseen continuation. This is convex piecewise linear in p, so one need only compare p=0,1/2,1. At the cap F₁=1−λ. For i>1 the fair choice is always optimal: the values under fair recursion lie in [−2λ,1−λ], hence F_(i−1)≥−2 and F_(i−1)≤2. These two inequalities are exactly the comparisons against force-continuing and force-switching. This also proves the Bellman lower bound for any history-dependent rule.

A run with cap i under the fair-until-cap rule has expected length L_i=2(1−2^(−i)), and expected cost C_i=2^(1−i) (only the cap incurs cost). Hence F_i=C_i−λL_i. Choose λ=(C_h+C_k)/(L_h+L_k), so F_h+F_k=0. In a stationary sequence the flux into a fresh zero run equals the flux into a fresh one run, by conservation of the probability that the bit is zero. Sum the expected lower bounds at the starts of these runs; all step costs are covered once, with only a bounded endpoint remainder on a finite observation window. This proves δ≥λ in stationarity. The explicit finite-state fair policy has a stationary law and attains equality.

For equal caps this also gives the exact symmetric frequency frontier. Let f be the *combined* stationary frequency of the two length-(h+1) constant words, no longer assumed forbidden. Sum their geometric prefix potentials as in the one-word theorem: the fair baseline is 2, the completion credit is 2^(h+1)f, and the largest bias coefficient is 2^(h+1)−2. Thus
```
f >= max(0, 2^(−h)−(1−2^(−h)) δ).
```
To see sharpness on the declining part, mix a stationary fair process with the stationary cap-h process in the appropriate proportions. The two laws are distinguishable from the infinite past (the iid law almost surely exhibits forbidden runs), so their observed conditional-bias costs really do average. Beyond the threshold the cap law itself attains zero under the stated budget.

## Exact arithmetic check

```js
function theory(h,k){
 const M=Math.max(h,k),D=1n<<BigInt(M);
 const num=(D>>BigInt(h))+(D>>BigInt(k)), den=2n*D-num;
 function dp(i) {
  let F=den-num;
  for(let j=2;j<=i;j++){
    const d=den<<BigInt(j-1),n=num<<BigInt(j-1);
    const stop=d-n, fair=F-n, go=d-n+2n*F;
    if(fair>stop||fair>go)throw Error("policy");
    F=[stop,fair,go].reduce((a,b)=>a<b?a:b);
  }
  return F<<BigInt(M-i);
 }
 if(dp(h)+dp(k)!==0n)throw Error("optimal ratio");
 return {num:String(num),den:String(den)};
}
let checks=0;
for(let h=1;h<=64;h++)for(let k=1;k<=64;k++){theory(h,k);checks++;}
console.log({checks,both4:theory(3,3),runs3and6:theory(2,5)});
```
