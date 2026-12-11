# A fixed doubled bit retains the log-log rare-sample correction

The [fixed doubled bit](https://github.com/eliottcassidy2000/math/commit/5a692c998453a2426f0da44e5cfd5ed71d049908) matches the leading rare-sample minimax success of exact fiber-size reads. It also matches the [log-log correction](https://github.com/eliottcassidy2000/math/commit/814634a723025e2601118ca6490b21df36676f21). No adaptation or stage-specific input is needed, only a randomized decoder of the count. This holds both in the limiting Poisson experiment and for the original finite binomial counts.

Write p≥3, ρ=n/p^B in the finite experiment with n≥1, L=log_p(1/ρ), and reverse the stage index to j=B−t. Let S_bit denote minimax success when each sample says only “doubled?” For L≥36,
```
L−log_p L−2 ≤ 1/S_bit ≤ L−log_p L+44.
```
The same constants work in the Poisson version with arbitrary ρ and j≥0. In particular this single fixed question has small-success intensity scale Θ_p(δ p^(−1/δ)), not only the same leading exponential in 1/δ. This is compatible with its strictly worse deep-sample error exponent at p=3 and p=5.

## Proof

The bit count Y has mean μ_j=ρ p^j(1−p^(−ceil(j/2))), with μ_0=0. It is binomial in the finite experiment with n draws, and Poisson in the limit. Adjacent positive means grow by at least p. In either model Var(Y)≤μ_j and 1−e^(−μ_j)≤Pr(Y>0)≤μ_j.

For the upper bound on success, put x=L−log_p L and F=floor(x). At j=0 the count is identically zero. For 0≤j≤F, sum the success contributions from the zero count (at most one by normalization of the decoder on that record) and positive counts (at most the sum of their probabilities). Thus for any worst-stage success S,
```
(F+1) S ≤ 1 + sum_(j=1)^F μ_j ≤ 1 + p^(F+1−L)/(p−1).
```
The extra term is at most 3/(2L), proving 1/S≥x−2. This argument needs no comparison of the marked experiments.

For the other direction, let J be the last stage with μ_J≤18/L. On count zero guess uniformly among 0,...,J. The bounds (1−1/p)ρp^j≤μ_j≤ρp^j at j≥1 show x<J+1≤x+4. The finite cutoff B cannot spoil the lower bound because B≥L. Every stage in the guessing window succeeds with probability at least A=(1−18/L)/(J+1). Note A≤2/L since x≥L/2.

On a positive count, pick one of three rules uniformly:
1. For the stages j>J with μ_j<1, assign guessing weight 12/(L μ_j) to each. The sum of these weights is at most one: the first such μ is greater than 18/L, and reciprocals form a tail bounded by a geometric series of ratio 1/p. Each such stage has Pr(Y>0)≥μ_j/2, so its unconditional success from this rule is at least 2/L.
2. Guess uniformly among j>J with 1≤μ_j<18. There are at most three, since the means grow at least threefold. Each gets unconditional success at least (1−e^(−1))/9>2/L.
3. Use the disjoint intervals [2μ_j/3,4μ_j/3] for μ_j≥18. The interval of the true stage contains Y with probability at least 1−9/μ_j≥1/2 by Chebyshev. This gives unconditional success at least 1/6 (the interval already requires Y>0).

Any leftover lottery mass and empty rule can be assigned arbitrarily. Thus S_bit≥A. Finally (J+1)/(1−18/L)≤x+44 for L≥36. The improvement over a leading-order decoder is that the rare positive record is *shared unevenly*: the lottery assigns more of it to stages whose positive event is less likely, with total weight bounded geometrically. Waiting until every remaining stage reliably produces a positive count would miss the log-log gain.

## Replay

The arithmetic replay checks window bounds and the decoder’s guaranteed successes in 492,342 finite or Poisson stage settings. It evaluates proved probability bounds, not an estimated minimax optimizer.

```js
function verify(){
 let checks=0, worstSlack=1;
 function evalOne(p,B,n,poisson){
  const L=B-Math.log(n)/Math.log(p);
  if(L<36)return;
  const cap=poisson?Math.min(B+20,Math.ceil(L)+30):B;
  const mu=Array.from({length:cap+1},(_,j)=>n*p**(j-B)*(1-p**(-Math.ceil(j/2))));
  let J=mu.findIndex(m=>m>18/L)-1;if(J===-2)J=cap;
  const early=(1-18/L)/(J+1),mid=mu.filter((m,j)=>j>J&&m>=1&&m<18).length;
  let low=0;
  for(let j=0;j<=cap;j++){
   const m=mu[j];let guarantee;
   if(j<=J)guarantee=(1-m)/(J+1);
   else if(m<1){
    const w=12/(L*m);low+=w;
    guarantee=w*(-Math.expm1(-m))/3;
   }else if(m<18)guarantee=(-Math.expm1(-m))/(3*mid);
   else guarantee=(1-9/m)/3;
   if(guarantee+1e-12<early)throw Error("decoder success");
   checks++;
  }
  const x=L-Math.log(L)/Math.log(p);
  const F=Math.floor(x),lower=(F+1)/(1+p**(F+1-L)/(p-1));
  if(low>1+1e-12||mid>3||lower<x-2-1e-12||1/early>x+44+1e-12)throw Error("bounds");
  worstSlack=Math.min(worstSlack,x+44-1/early);
 }
 for(const p of [3,5,7,11,17,31,101])for(let B=36;B<=82;B++)for(const n of [1,2,3,4,8,12,20,32,128,512,4096]){
  evalOne(p,B,n,false);
  evalOne(p,B,n,true);
 }
 return {checks,worstSlack};
}
console.log(verify());
```
