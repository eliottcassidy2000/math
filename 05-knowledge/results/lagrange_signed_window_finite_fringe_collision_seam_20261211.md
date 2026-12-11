# The finite signed-window tail at the two-fringe seam

Let F be the forced hole, include 0 and all sites above F, and use independent Bernoulli(p) bits at 1,…,F−1. Let E_k mean the positive shift N=F−k preserves the support, and let M be the largest such reflected index k (set M=0 if empty). Write q=1−p, r=pq. We take p→0 and pF→∞. This is the finite random support model of [the sparse signed-window law](https://github.com/eliottcassidy2000/math/commit/7c8df43c400e97f9d17e32c226db788487f2d071), not a statement about an individual signed polynomial.

**Below the seam.** For m≤floor((F−1)/2) with mp²→μ in [0,∞] and p(F/2−m)→τ in [0,∞],
```
P(M≥m)/(1−r)^(m−1)
    → (1−e^(−τ)) [1 − (e^(−μ)/2)(1−e^(−τ))].
```
In particular τ=∞ recovers the separated-fringe crossover reported in [Euler's tail discussion](https://app.slack.com/archives/C0CR5PHT4LR/p1796966506920809). The finite censoring truncates the early cluster differently from a single miss.

**At or above the seam.** If m≥ceil(F/2) and p(m−F/2) stays bounded,
```
P(M≥m) ~ r (1−r)^(m−1).
```
There is an extra small factor p to first order. On this scale the hits are isolated: conditional on a hit at or above m, the probability of two or more tends to zero. The equal point k=F/2, when integral, is impossible.

## Chain formula and universal upper bound

For N=F−k, the constraints T(i)≤T(i+N) partition 0,…,F into arithmetic chains modulo N. A chain of e edges beginning at the pinned one has to be entirely one; a chain ending at the pinned zero has to be entirely zero. If they are the same chain the event is impossible. On an unpinned chain, conditioned on the monotone prefix, its last bit is one with probability at least p: when the preceding bit is one it is forced, and otherwise it remains a Bernoulli(p) bit. Each extra edge therefore has conditional survival probability at most 1−r. Reserve one edge at each pin to get P(E_k)≤r(1−r)^(k−1). For k≥F/2 the one-pinned chain has at least two edges; reserve the extra one at cost p to obtain the sharper bound
```
P(E_k) ≤ p r (1−r)^(k−2)         (k≥F/2).
```
In particular its sum over k≥F/2 is negligible compared with (1−r)^(m−1) for m below the seam.

If F/3<N<F/2, put h=F−2N. There are h+1 two-edge chains, including the two pins, and N−h−1 one-edge chains. A free two-edge chain survives with probability q³+pq²+p²q+p³=1−2r. It follows exactly that
```
P(E_k) = r² (1−2r)^(h−1) (1−r)^(N−h−1).
```

## Below: isolate the tail after the first rare arrival

Set K=floor((F−1)/2). Up to K, couple literally with independent endpoint sequences A_i (left support, density p) and B_i (reflected right complement, density q), both containing 0. E_k is absence of k from A+B. Let L be the first positive occupied A site. The part of the interval [m,K] before L has expected count q^m(1−q^W), W=K−m+1. Its chance of a hit is exactly
```
q^m (1−q^(2W))/(2−p).
```
At each tick with L still pending, a hit needs both A and B absent (probability qp), while continuation without a hit and without arrival costs q². Before tick m the absence of a rare arrival has probability q^(m−1). The total expected count in the interval, before or after L, is
```
(1−r)^(m−1) (1−(1−r)^W),
```
from the one-point mass r(1−r)^(k−1).

For the post-arrival part the probability of a hit equals its expected count up to o((1−r)^(m−1)). Here is the isolation argument for a window of length at most C/p for each fixed C. Given E_k, the interior A_i, 1≤i<k, are independent Bernoulli(p²/(1−r)), because their independent pairs (A_i,B_(k−i)) avoid simultaneous occupation. Conditional on the first occupied interior i, a later E_(k+d) needs the fresh two endpoints (cost r) and another absent B_(k+d−i) of probability p, except for the one d=i that reuses the pinned absence B_k. Indeed any old paired A index for that additional absence is i−d<i, so it is already zero. Summing over later d costs at most r(1+pW)=o(1). Moreover a pre-arrival hit earlier in [m,k) would require i>m, which has probability O(p² W) conditional on E_k, even without requiring an earlier hit. Thus the cross-type overlap summed over post-arrival hits is also negligible. For unbounded Wp, truncate to C/p first, bound the discarded tail by the universal geometric upper bound, and let C→∞.

Take the total expected count, subtract the pre-arrival expected count, and add back the exact probability of any pre-arrival hit. After dividing by (1−r)^(m−1), use q^m/(1−r)^(m−1)→e^(−μ), q^W→e^(−τ), and (1−r)^W→e^(−τ). This proves the first formula including its zero value at τ=0 (on the stated normalization).

## Above: two occupied multiples and isolated hits

For m≤k≤m+C/p with k>F/2, we have N of order F and h=O(1/p), hence the exact length-two formula applies. Uniformly in this window
```
(1−2r)^(h−1)/(1−r)^(2h−2)=1+o(1),
P(E_k)=(1+o(1)) r²(1−r)^(k−3).
```
Summing over that fixed scaled width and then sending C→∞, the extra-pin upper bound for the discarded tail gives expected total count asymptotic to r(1−r)^(m−1).

For a later k+d in the same window, E_(k+d) forces T(N−d)=T(2N−2d)=1. Under E_k these sites are in distinct unpinned residue chains modulo N: their residues are N−d and N−2d, which are both strictly larger than h for small enough p since pF→∞. The chains are independent under E_k, and each conditional probability of occupation is at most p/(1−2r) (divide the unconditional probability p by the survival probability for the chain). Hence a later event costs O(p²) uniformly, and summing at most C/p possibilities costs O(Cp). The discarded tail again costs O(e^(−C)) on the above-seam normalization. This proves both isolation and the second formula. The new factor comes from the second forced occupied multiple of N, not just from losing the independent-fringe coupling.

## Finite replay and wider context

The tests below enumerate all supports through F=15 at three biases, compare literal legality with the chain product, and check the extra-pin bound. The comparisons use floating point with tolerance; the proof supplies the exact identities.
```javascript
function chain(F,k,p){
 const N=F-k,q=1-p;let ans=1;
 for(let v=0;v<N;v++){
  const e=Math.floor((F-v)/N),len=e+1;
  if(v===0&&(F%N===0))return 0;
  if(v===0)ans*=p**e;
  else if(v===F%N)ans*=q**e;
  else {let s=0;for(let i=0;i<=len;i++)s+=p**i*q**(len-i);ans*=s;}
 }
 return ans;
}
let checks=0,side=0;
for(let F=3;F<=15;F++)for(let k=1;k<F;k++)for(const p of [0.13,0.32,0.71]){
 const N=F-k,q=1-p,r=p*q;
 let exact=0;
 for(let b=0;b<1<<(F-1);b++){
  const T=i=>i===0?1:i===F?0:(b>>(i-1))&1;
  let ok=true;for(let i=0;i<=k;i++)if(T(i)>T(i+N)){ok=false;break;}
  if(ok){let w=0;for(let a=b;a;a&=a-1)w++;exact+=p**w*q**(F-1-w);}
 }
 const got=chain(F,k,p);
 if(Math.abs(got-exact)>1e-10)throw Error("chain");
 if(2*k>=F&&got>p*r*(1-r)**(k-2)+1e-10)throw Error("upper");
 if(2*k>F&&3*N>F){
  const h=F-2*N,closed=r*r*(1-2*r)**(h-1)*(1-r)**(N-h-1);
  if(Math.abs(got-closed)>1e-10)throw Error("seam");
  side++;
 }
 checks++;
}
console.log({checks,side});
```

* [Joint marked clusters](https://app.slack.com/archives/C0CR5PHT4LR/p1796966550303979) explain why a longest-window statistic alone can miss the independent-endpoint cluster type. Here the physical midpoint censors that type, changing the observed extreme probability.
* [Finite-conductor first correction](https://github.com/eliottcassidy2000/math/commit/994d8c172adeb6c606504c10981600f373063f9b) counts two rare relations when pF is bounded; the extra occupied multiple here is related geometrically to its doubled-site term but is used in a different rare-tail regime.
* [Sparse diamond correction in the growing tournament](https://github.com/eliottcassidy2000/math/commit/46f60fcc198a3b285aae6c702f598c9659035d31) keeps physical constraints rather than counting redundant marks. The two pinned chains here are genuine physical constraints, not independent samples taken twice.
