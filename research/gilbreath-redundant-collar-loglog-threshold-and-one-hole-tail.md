# Redundant collar coverage has a log-log threshold

2026-12-16. This is about a uniform CRT phase conditioned on the nine named endpoints surviving the wheel, not actual prime tuples. Start at 1 mod 6 and take the two 6/12 collars A=1212221 and B=1222121. After the initial gap 4, digit d contributes 6d. There are 15 remaining even holes for each collar. Let F_R(X) be the conditional probability that some hole has fewer than R distinct free-prime factors through cutoff X.

This complements the [exact optimal primorial hierarchy](https://github.com/eliottcassidy2000/math/blob/7b19d7323abd300732f88778a60c24a366eed30b/research/gilbreath-six-twelve-collar-all-redundancy-primorial-law.md), the [one-cover crossover](https://github.com/eliottcassidy2000/math/blob/32d2f624336648a63778f33c1488a0368e929e56/research/gilbreath-trace-alias-coverage-density-crossover-prime-67.md), and the [optimal phase polynomials](https://github.com/eliottcassidy2000/math/blob/3f4176633db0f3860cdc9e9389e68548a478fe97/research/gilbreath-robust-cover-phase-polynomials-and-density-reversal.md). Here both collars are tested at the **same** growing cutoff.

## Exact state and two limits

Beyond 31 all 24 offsets are distinct modulo every wheel prime p (they are even and span 70; the next prime is 37). So a uniformly chosen legal phase for p gives a unit hit to any particular hole with probability q_p=1/(p−9), at most one hit in total, and no hit with probability 1−15q_p. Conditioned CRT coordinates are still independent. For exact finite R the sufficient tail state is the histogram n_0,...,n_R of hit counts capped at R. With probability n_j q_p move a hole from j to j+1 for j<R; otherwise stay. This reduces labelled profiles to binom(R+15,15) possible histogram states. Unlike the one-cover state, the total number of deficient holes is not sufficient when R>1.

1. For any fixed integer R≥1, write L=log log X and let
   C=lim_(X→∞) (log X) product_(31<p≤X)(1−1/(p−9)).
   Then
   F_R(X) ~ U C L^(R−1)/((R−1)! log X),
   where U is the expected number of holes unhit through 31, conditional on endpoint survival at 31. The exact U values are 91597800/19712000 for A and 114101988/23760000 for B. Thus the limiting A/B failure ratio is **73605375/76067992**, independent of fixed R. In particular A has eventual lower conditional failure at every fixed redundancy. This does not assert an all-cutoff ordering at R>1.
2. If R=R(X) and (R−L)/sqrt(L)→t, the conditional probability of full redundant coverage tends to **(1−Phi(t))^15** for both collars, where Phi is the standard normal distribution function. In particular at floor(log log X) it tends to 2^−15, not 1/2. The same concentration gives full coverage with probability tending to 1 or 0 when this standardized threshold tends to −infinity or +infinity, respectively.

## Proof

The Mertens prime reciprocal estimate gives sum q_p=L+O(1), sum q_p^2=O(1), and C exists and is positive by comparison of the product with the classical Mertens product. For one named hole, its tail count is Poisson-binomial. The probability of exactly k tail hits is product(1−q_p) times the elementary symmetric polynomial e_k of q_p/(1−q_p). For fixed k, e_k ~ L^k/k!: in expanding the kth power of the sum, repeated indices cost O_k(L^(k−2)) for k≥2 because the sum of squares is bounded. For k=0,1 the equality with the corresponding power divided by k! is exact. If the hole is already hit at least once, its contribution to failure uses at most R−2 further hits (or is impossible at R=1), so it is lower order. If unhit, the R−1 term dominates. Summing gives U times the stated leading term. A simultaneous failure of any two holes forces at most 2R−2 hits in their union. The union is again Poisson-binomial with q replaced by 2q, so its probability is O_R(L^(2R−2)/(log X)^2). Bonferroni makes this overlap negligible.

For the second limit the tail sum has mean L+O(1) in every coordinate, variance L+O(1) there, and off-diagonal covariance −sum q_p^2=O(1). For every fixed scalar projection the centered independent summands are bounded; for a nonzero projection their total variance is asymptotic to L times the squared norm. The Lindeberg criterion and Cramer–Wold give independent standard normal coordinates after centering and scaling. The bounded initial offsets of the hole counts vanish on this scale, and the event threshold is a normal continuity set. Concentration or the same limit with arbitrary fixed t handles diverging standardized thresholds.

## Replay of the leading coefficient

```js
for(const [w,ez,ew] of [["1212221",19712000,91597800],["1222121",23760000,114101988]]){
 const E=[0,4];for(const d of w)E.push(E.at(-1)+6*Number(d));
 const H=Array.from({length:35},(_,i)=>2*i+2).filter(h=>!E.includes(h)&&h%3!==2);
 const L=[5,7,11,13,17,19,23,29,31].map(p=>[p,p-new Set(E.map(e=>e%p)).size]);
 const Z=L.reduce((v,[p,a])=>v*a,1);
 const W=H.reduce((s,h)=>s+L.reduce((v,[p,a])=>v*(a-Number(E.every(e=>e%p!==h%p))),1),0);
 if(H.length!==15||Z!==ez||W!==ew)throw Error(w);
}
```

The atlas mechanisms are [ordered residue-tree precision](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/residue-tree-precision/README.md) (keep the small-prime profile before quotienting), [mandatory wheel bridges](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-wheel-bridge-count-by-small-prime-masks.md) (one hit per large prime), and [erasing swaps](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/erasing-gap-swaps-and-primorial-alias-registers.md) (same wall trace need not imply same arithmetic coefficient). The limits do not bound actual prime gaps or actual prime-difference runs.
