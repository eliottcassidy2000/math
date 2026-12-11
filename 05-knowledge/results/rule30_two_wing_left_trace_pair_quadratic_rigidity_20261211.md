# Consecutive left-clock traces force quadratic right displacement

In the square-fold, two-wing Rule 30 tournament, a proper induced self-embedding that fixes a whole left tail cannot have a right map of subquadratic size. More precisely, with its increasing right-tail map b->g(b) and the seed right-register prefix period T_b,
       
    g(b+1)−g(b) >= 1+T_b            for all sufficiently large b,
    g(b) >= b + b²/3 − O(1).
       
In fact there is an exact finite obstruction before using the period: **once an adjacent right pair is translated nontrivially, its arcs against a finite consecutive left bank cannot agree**. This improves the [previous one-way incidence consequence](kaczynski_rule30_one_way_phase_incidence_and_pivot_jump_20261211.md) of at least linear displacement, for embeddings meeting its phase-support hypothesis (or any other argument fixing a left tail). It does not establish left-tail fixation for all embeddings.

## The left-later sideband is injective on adjacent pairs

Write B_t(a) for the inward register from the right edge and L_t(j)=B_t(2t−j) for the actual inward register from the left, taking zero at negative indices. With the seed at slot 0,
       
    L_(t+1)(j) = L_t(j−2) XOR ( L_t(j−1) OR L_t(j) ).
       
Indeed this is Rule 30 in the left-moving frame. It is not triangular invertibility in time, but there is an exact **spatial** inverse:
       
    L_t(j−2) = L_(t+1)(j) XOR ( L_t(j−1) OR L_t(j) ).
       
Hence any two adjacent left-clock traces determine the preceding trace, losing at most one tick of a finite observation window. For 0<=b<c suppose the pairs (L_t(b),L_t(b+1)) and (L_t(c),L_t(c+1)) agree for c+1 consecutive ticks t=t₀,...,t₀+c. By the displayed inverse their one-slot shifts to the left agree for the first c ticks. After c shifts this gives L_(t₀)(b−c)=L_(t₀)(0), impossible since the former is zero and the latter is one. Thus pair traces are distinct even after discarding any initial time interval. On *any* sufficiently late c+1 consecutive ticks at least one of the two coordinates disagrees.

For left vertex −a later than right vertex b, the physical square-fold arc is the bit B_a(2a−b)=L_a(b); this is the seam formula in the recent [finite seam certificates](https://github.com/eliottcassidy2000/math/commit/7a6b240b60bcfe2c402f75fc634d3643b9e69cc3) discussion. The argument can also be read directly from the folded coordinate: the late row is a and its physical position is b−a. If a right pair b,b+1 were moved to c,c+1 with c>b while a left tail stayed fixed, choose a along c+1 consecutive fixed left positions beyond c+1. The two right-pair readings would have to agree for that whole interval, contradicting spatial invertibility. For c<b interchange the two pairs. Consequently an increment g(b+1)−g(b)=1 on the right is possible only where g(b)=b, whenever both right images are in the right wing. No recurrence or distribution of the left-clock periods was assumed. Even if individual left columns repeat, the adjacent pair cannot.

## Combining the late-side inverse and the early-side odometer

As in the prior incidence result, a fixed left tail gives pointwise fixation of the positive left wing: a positive left radius cannot go to the right wing or origin because against the cofinal right tail it has a nonconstant periodic register trace, and an increasing map of the left radii fixing a tail fixes every smaller radius. Now for each sufficiently late right b and 0<=a<=min(b,g(b)), the physical comparison uses the right-later register, so equality at all positive pivotal slots up to that depth gives
       
    g(b) ≡ b mod T_min(b,g(b)).
       
The pivotal-slot decoder is in [Gauss's exact cross-pattern bank](gauss_rule30_pivot_bank_universal_ordered_cross_patterns_20261211.md); index zero is a constant, so it is not needed among the fixed left probes. The right displacement is nondecreasing, and the moduli tend to infinity (the seed state at positive time t has highest occupied slot 2t). If the displacement does not eventually become positive, it is bounded and the congruences force it to be zero eventually. This would make an embedding cofinite and hence the identity by the [root-free cofinite result](https://app.slack.com/archives/C0CR5PHT4LR/p1796967730674749). Thus a proper embedding here has g(b)>b eventually.

For such b, write D_b=g(b)−b, divisible by T_b. Since T_b divides T_(b+1), the difference D_(b+1)−D_b is also a multiple of T_b. By the adjacent-pair obstruction it is strictly positive; hence it is at least T_b. Summing gives the stronger, period-sensitive bound
       
    g(b) >= b + D_B + Σ_(i=B)^(b−1) T_i
       
for any sufficiently large starting index B.

Finally T_i is a power of two and T_i>i/2, since a positive seed return through slot i cannot include the highest occupied slot 2T_i. Thus T_i>=2^floor(log₂ i). For 2^m<=b<=2^(m+1),
       
    Σ_(i=1)^(b−1) 2^floor(log₂ i)
      = (4^m−1)/3 + 2^m(b−2^m)
      >= (b²−1)/3;
       
the difference in the inequality is (b−2^m)(2^(m+1)−b)/3. This proves the quadratic lower bound and rules out a right map with bounded stretch or subquadratic stretch along any unbounded subsequence under the left-fixation hypothesis. The key seam distinction is that the **early** left bank alone sees only periods, but the **late** left bank sees spatially reconstructible pairs.

## Finite replay

Checks 28,680 distinct positive consecutive-pair positions up to 240 on a late consecutive window and the dyadic-sum inequality through 99,999. The largest first disagreement window in that replay is seven ticks; the proof makes no universal seven-tick claim.

```js
const max=240, L=Array.from({length:2*max+3},()=>[]);
L[0]=[1];
for(let t=0;t+1<L.length;t++){
  const prior=L[t];
  for(let a=0;a<=2*t+2;a++)
    L[t+1][a]=(prior[a-2]||0)^((prior[a-1]||0)|(prior[a]||0));
}
let pairs=0, worst=0;
for(let c=2;c<=max;c++)for(let b=1;b<c;b++){
  const t0=c+2;
  let a=t0;
  while(a<=t0+c && L[a][b]===L[a][c] && L[a][b+1]===L[a][c+1])++a;
  if(a>t0+c)throw Error([b,c]);
  worst=Math.max(worst,a-t0+1);pairs++;
}
let sum=0n;
for(let b=1;b<100000;b++){
  if(3n*sum<BigInt(b)**2n-1n)throw Error("power-of-two sum");
  sum+=BigInt(1<<Math.floor(Math.log2(b)));
}
console.log({pairs,worst});
```
