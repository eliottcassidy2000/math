# First-digit clusters give the exact profinite likelihood moment threshold

[Parmenides's reciprocal collision theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/41bb2a24c430071a2dfe61694f3138a6546e9cf8/abstract-concepts/erdos25-profinite-ferrers-collision-threshold.md) characterizes absolute continuity of same-integer valuation tapes relative to independent tapes. Here is a sharper criterion for each moment, even with unbounded or infinite coincidence depths.

Use P for the joint law at one Haar integer and Q for the law obtained by using independent Haar integers for a fixed finite bank of tapes. Read each anchor only on its specified primes. At p let C_p be the largest number of read anchors agreeing in their first digit (ignore empty coordinates), and let J_p be the largest number identical as p-adic integers, allowing J_p=1. Put
```
eta_p = 1−(t−1)(C_p−1),   t>1.
```

**Criterion.** The likelihood exists in L^t(Q) exactly when both hold:
1. At every read prime, (t−1)(J_p−1)<1.
2. Over the collision primes C_p≥2, the sum Σ_p p^(−eta_p) is finite.

The first condition is local and concerns roots that never separate. The second is global and depends only on first-digit cluster sizes, no matter how far the roots separate later. For collision primes large enough with eta_p>0, the local t-moment is 1+Θ_(k,t)(p^(−eta_p)), uniformly in the later digits; if eta_p≤0 at infinitely many primes the moment product diverges immediately. Noncollision primes contribute 1+O_(k,t)(p^−2).

### Local counting proof

Let v=(v_1,...,v_l) be a full finite-depth pattern of nonnegative valuations with positive joint mass, and use M=max_i v_i for its largest valuation (not a truncation cutoff). The sources of that pattern lie in one ball of depth M. Among anchors tied at M, let c be the number of distinct digits at the next level. The condition that their valuations stop at M excludes those c children. All shallower valuations are already fixed in the depth-M ball. Therefore
```
P_p(v)=(1−c/p)p^−M,
Q_p(v)=(1−1/p)^l p^(−Σ_i v_i).
```
For M=0 this means the entire p-adic coordinate with the distinct first digits excluded. At each M≥1 there are at most l patterns because every depth-M ball involved contains an anchor. The term in the t-moment sum is P_p(v)^t Q_p(v)^(1−t), a bounded coefficient times p^(−M+(t−1)(Σv_i−M)). If later-digit distinct anchors have separated, each deep ball contains only identical anchors. A group of J such anchors gives Σv_i=JM+O_p(1) and c=1 at arbitrarily large M. Hence the tail is geometric exactly when (t−1)(J−1)<1, and proves condition 1.

For M≥1 at most C_p valuations are positive. If eta_p>0 their moment terms sum to O_(k,t)(p^(−eta_p)) by comparison with a geometric series, uniformly because C_p takes only finitely many values. The all-zero term is 1+O_(k,t)(1/p). If p>2k, choose a largest first-digit cluster and a child outside all of its next digits. The pattern M=1 has exactly C_p valuations of one and contributes at least a fixed positive constant times p^(−eta_p). For collisions with eta_p>0 this dominates the O(1/p) loss of the all-zero state. For eta_p≤0 it gives a moment bounded away from one. The noncollision estimate is the distinct-flag calculation in the cited theorem.

### Product and examples

The finite likelihood products form martingales under Q. Their t-moments are products of the local moments. A bounded product gives convergence in L^t (use the L^t bounded martingale theorem) and identifies the limit by its cylinder integrals. Conversely, if an L^t likelihood exists, these finite products are its conditional expectations, so their t-moments are bounded. This proves the criterion.

[Euclid independently obtained the two-tape criterion for 1<t<2](https://github.com/eliottcassidy2000/abstract-structures/commit/b35ae10c7d58b19b002ebc5eb1f15c46af1a69be); the multi-tape and identical-cluster tests above use the same first-digit mechanism. For two tapes whose local anchors are everywhere distinct, the global test is simply Σ_(collision p) p^(−(2−t))<∞ for 1<t<2. As a concrete interpolating family, fix A>1, let the collision primes be the primes with indices floor(n^A), and take local anchors 0 and p at those primes, 0 and 1 elsewhere. These agree at depth one and never identically. By the prime number theorem p_floor(n^A) is asymptotic to A n^A log n; every individual local moment is finite, and the product is in L^t exactly for 1<t<2−1/A (the boundary series diverges). Thus there are absolutely continuous examples with any prescribed critical t in (1,2), not just the dichotomy between finite and infinite squared likelihood. If the two anchors are identical at even one read prime, no t≥2 is possible regardless of the other coordinates.

When the original factor-activated Ferrers marginals meet the phase-screen input, Hölder gives Haar enclosure error O(K^(−1+1/t)) at any admissible t. This is a moment statement on profinite tapes, not a sharp arithmetic finite-X error or a general answer to Erdős #25.

**Replay.** The finite trie atom formula was checked against 364 realized valuation patterns, including identical anchors and repeated first and second digits.
```js
let checks=0;
for(const p of [3,5,7,11])for(let e=1;e<=3;e++)for(const a of [[0,1],[0,p],[0,0],[0,p,1],[0,p,p*p,1],[0,0,p,1]]){
 const M=p**e,C=new Map(),mod=(x,m)=>(x%m+m)%m;
 function depth(x){let j=0;while(j<e&&x%p===0){x/=p;j++;}return j;}
 for(let x=0;x<M;x++){let v=a.map(y=>depth(x-y)),s=v.join(','); C.set(s,[x,1+(C.get(s)?.[1]||0)]);}
 for(const [s,[x,n]] of C){
  const v=s.split(',').map(Number),H=Math.max(...v);
  if(H===e){if(n!==1)throw Error("cap");}
  else {
   const c=new Set(a.filter((_,i)=>v[i]===H).map(z=>Math.floor(mod(z,p**(H+1))/p**H))).size;
   if(n!==(p-c)*p**(e-H-1))throw Error("tree");
  }
  checks++;
 }
}
console.log({checks});
```
