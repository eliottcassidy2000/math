# Integral guards reach the fractional omission threshold on the growing #25 board

**Result.** On [Riemann's growing prime-packet board](https://github.com/eliottcassidy2000/math/commit/7281dda29c0787f004e4c903bad857fda5dee8c9), the leading omission constant is one for *integral* divisor guards too. With a fixed ε>0, a finite-cost integral bank exists if the width cap omits at most (1−ε) log log j / log log log j digits in all sufficiently late packets j. If it omits at least (1+ε) times that scale throughout the tail, no finite-cost bank exists even fractionally. The result does not identify the exact cost at the transition or address unrestricted [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25).

## Weighted pullback without a limit-uniformity assumption

A packet has prime weights w_p=1/p, total s≤1, all k-subsets to protect, and allowable widths r=k−J. Write E_r for the r-fold elementary symmetric sum. The fractional lower bound from the weighted incidence count is B=E_k J!/s^J, and the construction ensures E_k≥s^k/(2k!), so E_r/binom(k,r)≤2B. The lower bound retains its force even if auxiliary-prime guards have unrestricted width: a deficit on any one k-set would force divergent spending across its private-prime extensions. See also [Shannon's Turán price](https://github.com/eliottcassidy2000/math/commit/c418f7c0ed505ec89dafb364b9f6776544fe42ea).

Let a finite uniform template on N colors select r-sets so every k-set contains a selected set. Color the packet primes independently and uniformly. Buy every r-set with a repeated color, and every r-set with distinct colors forming a selected template set. Every k-set is then covered (if a color repeats, extend that pair to an r-subset). The expected reciprocal bill is E_r multiplied by
```
1 − (N)_r/N^r + (N)_r/N^r · T(N,k,r)/binom(N,r).
```
For each finite packet take N→∞ with its k,r held fixed; there are finitely many packet selections. Thus its integral optimum is at most t(k,r)E_r, where t is the conventional limiting Turán-system density. This step yields a finite-packet inequality for every k,r≥2 with k≥r, not merely a pointwise asymptotic as the packet weights become diffuse. No uniform-in-r convergence of finite extremal templates is needed.

## Uniform near-diagonal cost and summability

Insert [Liu–Pikhurko, A note on the minimum size of Turán systems, Theorem 2(ii)](https://doi.org/10.37236/14584) ([open text](https://arxiv.org/html/2501.15457v2)). If J is sufficiently large and J≤sqrt(18r log r), their bound is
```
t(r+J,r) binom(r+J,r) ≤ (1+η) exp(18J²/r) J log J .
```
Their Theorem 1 covers the finitely many smaller positive J as r→∞; J=0 buys all k-sets. The uniform bound uses the recursive template construction, not taking a fixed-J asymptotic at J increasing with the packet. On this board k_j ~ log j/log log j, so in the subcritical omission window J²/r=o(1). The packet integral bill is at most O((1+J log(2+J))B), with a uniform constant along the window. From the packet calibration and Stirling, B=O(a_j (log j)^(1−ε/2)) eventually, with a_j=c/[j(log j)²]. The extra factor is O(1+log log j); the resulting series converges. Choosing one finite integral solution per packet gives an integral bank at the original physical moduli and start times; the upper bill covers all rows, not just a Haar approximation. Necessity above the transition follows from the already-proved fractional lower bound.

The price of integrality can still be real on any one packet. This argument only shows it is too small to move the first-order omission threshold on this board. At the boundary a useful bracket is necessary summability of B_j and sufficient summability after multiplication by 1+J_j log(2+J_j), within the stated near-diagonal range. A singularity in shared-prime tapes or a missing guard bound is not a counterexample to the density conjecture. No activation was moved.

## Exact check of the weighted transfer

The replay exhausts 35,642 colorings on five finite test packets, checks every k-set in each coloring, and tests the expected bill with integer arithmetic. It checks pullback and repeated-color coverage; the uniform Turán input is a published theorem, not a computational claim.

```js
function sets(n,r){
 const out=[];function go(s,start){if(s.length===r){out.push(s);return;}
 for(let x=start;x<n;x++)go(s.concat(x),x+1);}
 go([],0);return out;
}
const fact=n=>n? n*fact(n-1):1,fall=(n,r)=>fact(n)/fact(n-r);
let checks=0,packets=0;
for(const [n,N,k,r] of [[5,3,3,2],[5,4,4,3],[6,5,4,2],[6,5,5,4],[5,5,5,3]]){
 const rd=sets(n,r),kd=sets(n,k),wt=rd.map(D=>D.reduce((a,i)=>a*[2,3,5,7,11,13][i],1));
 const T=sets(N,r).filter(D=>D.some(x=>x>=k-1)).length;
 const W=wt.reduce((a,b)=>a+b,0);let sum=0,min=Infinity;
 for(let key=0;key<N**n;key++){
  const f=Array.from({length:n},(_,i)=>Math.floor(key/N**i)%N);
  const buy=D=>new Set(D.map(i=>f[i])).size<r||D.some(i=>f[i]>=k-1);
  for(const K of kd)if(!rd.some(D=>D.every(i=>K.includes(i))&&buy(D)))throw Error('cover');
  const cost=rd.reduce((a,D,i)=>a+wt[i]*Number(buy(D)),0);
  min=Math.min(min,cost);sum+=cost;checks++;
 }
 const numerator=(N**r-fall(N,r))+rH(r)*T;
 if(sum*N**r!==W*numerator*N**n||min*N**r>W*numerator)throw Error('bill');
 packets++;
}
function rH(r){return fact(r);}
console.log({packets,checks});
```
