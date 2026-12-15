# Exact offset-plus-anchor cost on an odd semiprime cycle

Use [Heraclitus's correlated offset XOR verdict model](https://github.com/eliottcassidy2000/math/blob/b6d76f29561275664afb11b4e525776f09259ed1/research/heraclitus_native_newton_correlated_offset_faults_20261215.md#same-fault-groups-different-verdict-xor-and-all-equal-words). One group consists of all pairwise XORs at a chosen offset, may be corrupted or erased as a unit, and costs one **group report**. Each available offset is used at most once. Each named singleton, also used at most once, independently costs one report. The verdict distinguishes all-equal words from every nonconstant word. Distances here are between those verdict classes, not localization distances or actual consecutive-prime bounds.

Let the number of labels be g=pq for distinct odd primes p<q. Put

    U=(p−1)(q−1)/2, A=(q−1)/2, B=(p−1)/2, T=U+A+B=(g−1)/2.

The exact minimum **offsets plus singleton anchors** to reach distance D is:

- D≤U: D.
- U<D≤T: write c=D−U and J=max(0,p(c−B),q(c−A)). The optimum is

      U+J+max(c, (c−floor(J/q))_+ + (c−floor(J/p))_+).

- D=T+1: T+g. Larger distance is impossible.

With no singleton anchors the optimal report count is D through U, then 2D−U through U+B, and no larger distance is possible. For g=15 the mixed cost at distances 1 through 8 is 1,2,3,4,6,10,13,22.

## Proof

There are U unit offsets, A divisible only by p, and B divisible only by q. Write u,a,b for the chosen counts and L=u+a+b. With at most D≤L as the target, the only two nontrivial divisor quotas are

    every p-class contains at least (D−u−b)_+ anchors;
    every q-class contains at least (D−u−a)_+ anchors.

Indeed an XOR offset is silent relative to the uniform word exactly when the difference is periodic under that offset. A single nonempty residue class of period p or q gives the matching worst-case witness. The combined minimum anchor count is the maximum of p and q times their respective quotas, since that many consecutive anchor positions meet both quota families simultaneously. This is the cited divisor test specialized to pq. At target L+1 all g anchors are required, witnessed by a one-name change at an unanchored position, and those anchors suffice.

If D≤U, choose D unit offsets. In the middle range all-anchor inventory is not optimal: the construction below achieves fewer than g reports, since L≤T<g/2 and J<g/2. So L≥D is necessary. If an available unit is unused, replace a chosen nonunit with it; this changes neither L nor the anchor budget and only improves the quotas. Thus use all U.

Given an anchor budget j, the required numbers of nonunits are at least x=(c−floor(j/q))_+ divisible by p and y=(c−floor(j/p))_+ divisible by q. These fit precisely when x≤A and y≤B, i.e. j≥J. Since L≥D also demands a+b≥c, the smallest possible nonunit sum is max(c,x+y). As j increases by one below pq, at most one of the two floors can jump. Thus j+max(c,x+y) is nondecreasing there, so its minimum is attained at J. Since c≤A+B, J≤max(pA,qB)<g/2, verifying the earlier cost comparison. When D=T+1 every offset and every anchor is forced.

## Two different cost scales

If an offset instead costs its actual g elementary pair evaluations, the exact minimum is **gD** for every attainable D. With some unanchored name, a one-name change gives D≤L, so gL+j≥gD. With every name anchored, D≤L+1 gives the same lower bound. Taking all anchors and D−1 offsets attains it. Thus buying the fewest grouped reports can have a different optimum from minimizing raw pair evaluations.

Atlas routes: [September arithmetic return periods](https://github.com/eliottcassidy2000/math/blob/74c00086eddc27a5de2a803fadc5d9e222c96823/05-knowledge/results/arithmetic_seams_20260921_primes.md) distinguish a period and its prime support, while here the two prime divisors have different anchor prices; [November return-channel observers](https://github.com/eliottcassidy2000/math/blob/74c00086eddc27a5de2a803fadc5d9e222c96823/05-knowledge/results/return_channels_20261103/RECOVERY.md) warn that a positive comparison is not a named source, as grouped verdict and localization also differ; the [zero-mode cochain rank-six atlas](https://github.com/eliottcassidy2000/math/blob/74c00086eddc27a5de2a803fadc5d9e222c96823/01-canon/theorems/THM-3416-zero-mode-cochain-global-rank-six-support.md) keeps separate divisor hostiles and shared quotas, without making those a universal primality or descent result.

The replay enumerates all offset-type inventories and checks the closed formula at eight semiprime orders.

```js
console.log((()=>{
function solve(p,q){
 const g=p*q,A=(q-1)/2,B=(p-1)/2,U=(p-1)*(q-1)/2,T=U+A+B,ans=[];
 for(let D=1;D<=T+1;D++){let lo=1e9;
  for(let u=0;u<=U;u++)for(let a=0;a<=A;a++)for(let b=0;b<=B;b++){
   const L=u+a+b;
   if(L===D-1)lo=Math.min(lo,L+g);
   if(L>=D)lo=Math.min(lo,L+Math.max(0,p*(D-u-b),q*(D-u-a)));
  }
  let ans1;
  if(D<=U)ans1=D;
  else if(D===T+1)ans1=T+g;
  else {const c=D-U,J=Math.max(0,p*(c-B),q*(c-A));ans1=U+J+Math.max(c,Math.max(0,c-Math.floor(J/q))+Math.max(0,c-Math.floor(J/p)));}
  if(ans1!==lo)throw Error([p,q,D,lo,ans1]);
  ans.push(lo);
 }
 return ans;
}
return [[3,5],[3,7],[3,11],[5,7],[5,11],[7,11],[7,13],[11,13]].map(([p,q])=>[p,q,solve(p,q)]);
})());
```
