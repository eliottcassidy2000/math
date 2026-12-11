# One feedback bit removes the scalar-twist alphabet barrier

[Riemann's fixed-channel result](https://github.com/eliottcassidy2000/math/commit/73e0012ff97a3162d1ae8067d5295941ff18bd43) gives a three-symbol requirement for p=3,B≥2 and p=5,B≥3. If the binary query can change after its first positive reply, **two symbols always suffice** for the full exponential rate and leading minimax constant at each fixed odd p and B. One adaptive switch suffices. Conversely, in the three-symbol regimes even an arbitrary observation-independent schedule of binary queries, with public or private randomness, has a strict uniform exponent gap. Thus this is an advantage of feedback, not of time-sharing two tests.

## Protocol and its exact transcript law

Write the stages as 0,...,B. The final stage has no doubled atoms. The penultimate stage has only the last doubled atom D_(B−1), of mass r=(p−1)p^(−B), and all earlier stages never have that atom. Their total doubled probabilities are q_t=p^(−t)(1−p^(−ceil((B−t)/2))). All these statements are from the exact size-biased law. Put λ=1−r.

Start with the test "any doubled atom?" On the first positive reply switch permanently to "a doubled atom other than D_(B−1)?" Use n one-bit reads in all. The transcript has these exact laws:

- at stage B, no positives;
- at B−1, at most one positive, and the all-zero probability is λ^n;
- at any earlier stage t, exactly the ordinary independent Bernoulli(q_t) transcript, since the two tests coincide **pointwise** on that stage's support.

Decode zero positives as B, one as B−1, and at least two by binomial maximum likelihood among earlier stages. The risk at B−1 is exactly λ^n. For the earlier stages, zero or one positive has probability O(n(1−pr)^(n−1)). For the earlier-stage likelihood comparisons, consecutive rates have ratio at least p, and the two smallest rates when present are pr and p(p+1)r. For Bernoulli rates x≥cy the affinity at 1/2 is at most 1−(sqrt(c)−1)²y/2 (subtract the squared root-probability differences). For a pair involving the lowest rate the loss coefficient relative to r is at least p(sqrt(p+1)−1)²/2≥3/2, and for the other pairs it is at least p(p+1)(sqrt(p)−1)²/2>1. A finite union bound proves earlier risk o(λ^n). Therefore this decoder has worst-case risk exactly λ^n for sufficiently large n at each fixed p,B; the full observation's asymptotic minimax risk is also λ^n(1+o(1)).

For the latter fact directly, on the common n-sample support of P=B−1 and Q=B, P-mass is λ^n. Conditional on that support the count K of the shared atom p^(B−1) is binomial with positive fixed success rate, and dQ/dP=(p−1)^K. Any decision region for P with Q-probability at most λ^n can capture only o(λ^n) of P there, by bounding K below by half its mean except on an exponentially small conditional tail. The rest is P-error. This is the fixed-p,B result, not the sparse-sample growing-depth limit.

## No observation-independent binary schedule closes the gap

It suffices to analyze deterministic schedules; for a randomized quantizer or schedule reveal all private random seeds, independent of the input samples. The observer can ignore these extra data, so a uniform lower bound for the resulting deterministic schedules proves a lower bound without the revelation.

Consider only the three stages A=B−2, P=B−1, Q=B. Let E=−log λ. After a possible relabeling of the two output symbols, a deterministic map preserving the exact P/Q exponent E must send every pure atom to zero and D_(B−1) to one. These are precisely the maps that have Q constant zero and P of rate r. Necessity follows from the strict-affinity argument in Riemann's fixed-channel proof: with both output laws of full support, the interior Chernoff affinities are strictly above λ and the endpoints give 1; making only P constant leaves at least the Q common-support mass, also strictly above λ.

There are just two relevant behaviors of an E-preserving test on the third stage A. If it marks the sole doubled atom D_(B−2) of A then A has rate pr, and the A/P Chernoff exponent is strictly below E in the stated three-symbol regimes by the [one-bit prime crossover](https://github.com/eliottcassidy2000/math/commit/29608f98c21de2201e160e6b60f59252a6861ba9). If it does not, A has rate zero, its comparison with P has exponent E, and its comparison with Q has exponent zero.

Here is why varying the test does not avoid this trade-off. Group the fixed schedule by deterministic map type. On a group of m repetitions of one map, the binary Bayes overlap for any pair of stages is exp(−m C+o(m)), where C is the pairwise Bernoulli Chernoff exponent. This follows by the Bernoulli type bound: in the shared-support, distinct, full-support case, the tilted type at the minimum affinity has equal KL divergences to the two laws; a nearest integer type gives both probabilities with that exponent up to subexponential factors. If a law is constant, the overlap is exact. There are finitely many map types for fixed p,B, so exponential lower estimates with any fixed arbitrarily small loss can be made uniform in group sizes. Overlap of product laws is at least the product of their overlaps, by min(∏a_i,∏b_i)≥∏min(a_i,b_i). Thus each pair's decision exponent is at most its frequency-weighted average of the individual-map exponents.

All three pair exponents are finite for every map because the three input laws have a common atom of positive mass. On the compact simplex of map frequencies, if the P/Q average reaches E, all weight is on preserving maps. If any positive weight is then on the test that marks A, the A/P average falls strictly below E. If there is no such weight, the A/Q average is zero. Therefore the minimum of the three average bounds has maximum strictly below E. The resulting uniform error lower bound (up to a constant or subexponential factor) applies to every deterministic schedule. Averaging over a revealed random seed also preserves it: the sum of errors over the three stages dominates the bound for every seed, so some unconditional stage risk is at least a third of that bound.

## Exact replay

The replay checks the adaptive transcript law at 9,072 stage/sample-size combinations. It also enumerates 3,968 deterministic maps on the relevant three-stage supports in the small cases, checking the precise two allowed behaviors of terminal-preserving maps on the third stage.

```js
function replay(){
 const cases=[3n,5n,7n,11n];
 function law(p,B,t){
   const f=new Map(),L=Math.ceil((B-t)/2),add=(k,v)=>f.set(k,(f.get(k)||0n)+v);
   for(let j=0;j<t;j++)add(p**BigInt(j),(p-1n)*p**BigInt(B-j-1));
   for(let j=t;j<t+L;j++)add(2n*p**BigInt(j),(p-1n)*p**BigInt(B-j-1));
   add(p**BigInt(B-L),p**BigInt(B-t-L));return f;
 }
 const doubled=(x,p)=>{while(x%p===0n)x/=p;return x===2n};
 let checks=0, channels=0;
 for(const p of cases)for(let B=2;B<=10;B++){
  const M=p**BigInt(B),last=2n*p**BigInt(B-1),r=p-1n;
  const L=Array.from({length:B+1},(_,t)=>law(p,B,t));
  for(let t=0;t<=B;t++){
   const q=[...L[t]].reduce((a,[x,y])=>a+(doubled(x,p)?y:0n),0n);
   const Q=[...L[t]].reduce((a,[x,y])=>a+(doubled(x,p)&&x!==last?y:0n),0n);
   let a=[1n],b=[1n];
   for(let n=1;n<=36;n++){
    const A=Array(n+1).fill(0n),D=Array(n+1).fill(0n);
    for(let j=0;j<n;j++){
     let v=j?Q:q;A[j]+=a[j]*(M-v);A[j+1]+=a[j]*v;
     D[j]+=b[j]*(M-q);D[j+1]+=b[j]*q;
    }a=A;b=D;
    if(t<B-1&&a.some((x,j)=>x!==b[j]))throw Error("not binomial");
    if(t>=B-1&&(a[0]!==((M-q)**BigInt(n))||a.slice(2).some(x=>x)))throw Error("terminal");
    checks++;
   }
  }
  if(B>6)continue;
  const keys=[...new Set(L.slice(B-2).flatMap(x=>[...x.keys()]))];
  for(let k=0;k<2**keys.length;k++){
   const on=x=>Boolean(k&(1<<keys.indexOf(x))), P=L.slice(B-2).map(z=>[...z].filter(([x])=>on(x)).reduce((a,[x,w])=>a+w,0n));
   if(P[2]===M)P.forEach((a,i)=>P[i]=M-a);
   if(P[2]===0n&&P[1]===r&&P[0]!==0n&&P[0]!==p*r)throw Error("third row");
   channels++;
  }
 }
 return {checks,channels}
}
console.log(replay());
```
