# Symmetric tree feedback helps finitely, but cannot save a sampling exponent

[Euler's symmetric three-read argument](https://github.com/eliottcassidy2000/math/blob/f9a4b3742d61f9d37fc95ff71eb86f7462529375/research/euler-broadcast-three-leaf-majority-geometry.md) shows that the [asymmetric three-read gain](https://github.com/eliottcassidy2000/math/blob/b5dd1469f3db5144db3bf7aa4ac22636a4ad6f8e/research/tree-broadcast-adaptive-leaf-feedback-first-gain.md) cannot occur at that same budget under a fair symmetric channel. It does occur at six reads. Nevertheless **no adaptive exact-leaf policy improves the exponential sample-size threshold** for a fixed symmetric positive channel with dλ²>1. This is about reading one previously unread leaf at a time, not general pooled comparisons.

## A history-conditioned single-read bound

For a binary channel with strictly positive p,q and p+q<1, put
```
 θ = (sqrt((1−p)(1−q))−sqrt(pq)) /
     (sqrt((1−p)(1−q))+sqrt(pq)).
```
For symmetric p=q, θ=λ=1−p−q. Fix any feasible deterministic adaptive history and the next queried depth-n leaf. The history merely conditions on a *named set of earlier leaf labels*: since the query policy is fixed, the sequence of selected addresses adds no hidden constraint beyond those labels. A randomized policy can be conditioned on its seed.

Sum out side subtrees along the path to the new leaf. By tree factorization, each conditional transition along the path is the original 2×2 transition matrix tilted by a positive column vector and then row-normalized. The same tilt applies for either root hypothesis; it accounts for the downstream evidence, including branches off the path. If z is the ratio of the two positive column weights, the difference in the tilted probabilities of child state 1 is
```
 ((1−p)(1−q)−pq) z / [((1−p)+pz)(q+(1−q)z)].
```
Its maximum over z>0 is θ (divide the denominator by z and minimize its reciprocal-linear plus linear terms). Thus the conditional total variation difference for the new leaf under the two root states is bounded by θ^n, uniformly in the history. This is a path calculation with conditional fields, in the tree/Ising model of [Evans–Kenyon–Peres–Schulman](https://users.cms.caltech.edu/~schulman/Papers/evansKPS00Ising.pdf), not an assumption that adaptively sampled leaves are independent.

The newly queried bit has conditional probability in [δ,1−δ] for δ=min(p,q,1−p,1−q)>0, because the final edge to a previously unobserved leaf has no observations below it. For posterior root probability β, its conditional mutual information is at most β(1−β) θ^(2n)/[δ(1−δ)], by the elementary Bernoulli bound KL≤chi-square against the mixture. Sum the bound along the adaptive chain (or up to a stopping time with expected m reads, padding terminated histories by deterministic dummies). For fair root,
```
 TV(transcript | 0, transcript | 1)^2
   ≤ 2 I(root; transcript)
   ≤ m θ^(2n) / [2δ(1−δ)].
```
Thus o(θ^(−2n)) adaptive leaf reads cannot reconstruct the root.

On the symmetric line θ=λ, and the [common-ancestor second moment](https://github.com/eliottcassidy2000/math/blob/6a03332b888f2f715b7eeb404d0128e29281022e/research/tree-broadcast-named-leaves-thinning-and-census-cut.md) attains order λ^(−2n) with a nonadaptive hard budget when dλ²>1. Indeed choose a uniformly random set of exactly m leaves, independently of labels. Its pair inclusion probability is at most (m/d^n)^2, so the normalized second-moment upper bound for the revealed spin sum is no worse than Bernoulli thinning at rate m/d^n. The resulting average advantage implies a deterministic set with at least that advantage. The finite feedback gains therefore cannot change the symmetric exponent. For positive asymmetric channels θ may be larger than λ; the lower bound and the fixed-thinning upper bound need not match. The singular q=0 case is outside the conditional information estimate.

## A smallest budget for this particular symmetric example

Take depth three, binary branching, p=q=1/3. Exact conditional likelihoods have denominator 3¹⁴. Twice that denominator times fair-prior success is shown below:
```
budget      best fixed     best adaptive
1             4960116           4960116
2             4960116           4960116
3             5047596           5047596
4             5047596           5047596
5             5105916           5105916
6             5107860           5111748
```
The six-read gain is 8/19683. This proves no claim that all other symmetric trees need at least six reads to benefit. The small replay below handles all sets and policies for this eight-leaf example exactly:
```js
const N=8,L=1<<N,all=L-1,W=new Map,M=new Map;
function mass(mask,val){
 const k=val*L+mask;if(W.has(k))return W.get(k);
 let q=Array.from({length:N},(_,i)=>mask>>i&1?(val>>i&1?[0,1]:[1,0]):[1,1]);
 while(q.length>1){
  const w=[];for(let i=0;i<q.length;i+=2){
   const [a,b]=[q[i],q[i+1]];
   w.push([(2*a[0]+a[1])*(2*b[0]+b[1]),(a[0]+2*a[1])*(b[0]+2*b[1])]);
  }q=w;
 }
 return W.set(k,q[0]).get(k);
}
function opt(mask,val,left){
 const k=(val*L+mask)*N+left;if(M.has(k))return M.get(k);
 let ans=Math.max(...mass(mask,val));
 if(left)for(let i=0;i<N;i++){
  const bit=1<<i;if(!(mask&bit))ans=Math.max(ans,opt(mask|bit,val,left-1)+opt(mask|bit,val|bit,left-1));
 }
 return M.set(k,ans).get(k);
}
const exp=[[4960116,4960116],[4960116,4960116],[5047596,5047596],[5047596,5047596],[5105916,5105916],[5107860,5111748]];
for(let b=1;b<=6;b++){
 let best=0;
 for(let s=1;s<=all;s++)if(s.toString(2).replace(/0/g,"").length===b){
  let z=0;for(let j=s;;j=(j-1)&s){z+=Math.max(...mass(s,j));if(!j)break;}
  best=Math.max(best,z);
 }
 if(best!==exp[b-1][0]||opt(0,0,b)!==exp[b-1][1])throw Error("budget "+b);
}
```

The [marked comparison atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) distinguishes an honest conditional observation from evidence about a quotient. Here conditioning changes the local field but not the maximum contraction of a symmetric edge. This is different from the [Gilbreath adaptive fault-budget model](https://github.com/eliottcassidy2000/math/blob/050f71b7d9746859b91a6afceba99d11aecdfd18/research/gilbreath-frontier-four-error-adaptive-fourteen.md), where conditional branches retain separate adversarial budgets, and from [binary covariance-bank recovery](https://github.com/eliottcassidy2000/math/blob/8865b596064e1581d7d4295f44d01ef4bfb1fadb/research/tree-covariance-four-cycle-bank-and-fault-thresholds.md), which recovers the geometry from exact pair parameters rather than guessing the latent root from a single sample.
