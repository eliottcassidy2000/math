# Rank five needs at most eleven; a stronger linear lower bound

The [rank-four proof](https://github.com/eliottcassidy2000/math/blob/237f83452c9d0b7423996eb2b4014772ce6742b8/research/random-chowla-rank-four-nine-stationary-uniform-bound.md) settles that rank at nine and gives a first rank-five upper bound of twelve. Here **eleven suffices** for rank five. The proof combines incident parity with the missing-check denominator, requiring no code census. Separately, optimizing [the random-code obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/c11bffff782492721fb2f8e53d1a60e18a2817f7/research/parity-gaussian-linear-rank-universal-stationary-cutoff.md) raises its asymptotic lower coefficient from 1/2 to an explicit constant about 0.7167.

## Rank five

Use the same largest-row stationary equation h(z)=B/(1+B+C), positive envelope, and notation. Now the incident affine plane has 16 checks and the nonincident subspace has 15 nonzero checks. As before each corner of the incident box takes each product at either zero or U_a=z^(weight a); its denominator correction is at least 1/8 times the sum of U_(a+b) over pairs of active incident checks. This is the same multiplicity argument as in [rank three](https://github.com/eliottcassidy2000/math/blob/3086bcdf45aaa6e440069915308691bd1dc372f3/research/random-chowla-rank-three-seven-exact-gaussian-threshold.md), with eight representations per nonincident sum.

If at least eight incident weights are even, use B≤8z^11+8z^12. Should all incident weights be odd, call an incident word short if it has length eleven, long otherwise. If at least four are long, use B≤12z^11+4z^13. A corner with at most 14 active checks uses B≤14z^11. In all three cases ignore C. For the remaining corner cases write k=15 or 16 for the number active and s≥k−3 for the number of active short words.

There cannot be sixteen short checks. If there were, then with n nonzero columns and m≥1 copies of the maximum row type, the sum of the incident weights is 8(n+m)=176; therefore n+m=22. The sum of nonincident weights would be 8(n−m)≤160, but parity forces those 15 weights all even and at least twelve, hence a total at least 180. This uses linearity of weight parity, as in rank four.

Use only pairs among the s short checks. At a column of any type other than the maximum row type, at most eight of the full 16 incident checks miss that column. Thus if t of the s short checks use it, it contributes t(s−t)≤8t to their total pair distances. At the maximum row type its contribution is zero, although all s checks contain all m copies. The total pair distance is therefore at most 8s(11−m)≤80s. The mean pair distance is at most 160/(s−1). By convexity of t↦z^t and the eightfold representation bound, the denominator contribution is at least

    [s(s−1)/16] z^ceil(160/(s−1)).

Use the numerator bound B≤s z^11+(k−s)z^13. The ratio B/(1+B+C) is monotone in the appropriate two directions, so the exact scalar certificate below excludes every case. It uses h(z)/z^4 on intervals, evaluating the increasing positive-series lower bound at the left endpoint; the numerator polynomial after dividing by z^4 is evaluated at the right endpoint and the denominator at the left. There are 10 cases and 4,096 intervals, all integer arithmetic. No estimate here settles the optimal rank-five threshold.

## Optimizing the lower rate

Let d_r be the least universal safe dependency weight at rank r, and H_2 the binary entropy. For any n/r→α>1 and d/n→δ<1/2 with α(1−H_2(δ))>1, the usual random matrix and binomial union bound give a rank-r code of length n and minimum weight at least d. Every nonzero input to the random generator is a uniform binary word; the strict exponential inequality leaves positive probability of excluding all bad inputs and ensures full rank.

A uniform dual-code sign word takes the all-positive value with probability 2^{r−n}. Its single contribution at common tilt 1 already exceeds the proposed Gaussian moment if n−(n−r)log 2>n/2. In the limit this holds for α<α_* = (1−1/(2 log 2))^(−1). Hence

    liminf_(r→∞) d_r/r ≥ α_* H_2^(-1)(1−1/α_*) ≈ 0.7166988,

where the entropy inverse is on [0,1/2]. Take α and δ approaching the indicated values strictly from below. For a fully rational witness to an improvement, take α=7/2 and δ=4/21, giving the coefficient 2/3: H_2(4/21)<5/7 is exactly 21^21 < 2^15·4^4·17^17, and log 2<7/10 gives the strict all-positive comparison. This is a lower bound on the leading coefficient, not an asymptotic equality and not an arithmetic realization.

## Standalone replay

```js
const Q=4096n,J=28,S=16n;
const den=Array.from({length:J-1},(_,k)=>BigInt(3+2*k)).reduce((a,b)=>a*b,1n);
const H=[];let s=0n;for(let j=2;j<=J;j++){s+=den/BigInt(2*j-1);H[j]=s;}
const com=den*Q**BigInt(2*J-4);
const test=[[[[8,11],[8,12]],[]],[[[14,11]],[]],[[[12,11],[4,13]],[]]];
for(const k of [15,16])for(let s=k-3;s<=15;s++){
 const power=Math.ceil(160/(s-1));
 test.push([[[s,11],[k-s,13]],[[s*(s-1),power]]]);
}
for(let a=0n;a<Q;a++){
 let P=0n;
 for(let j=2;j<=J;j++)P+=H[j]*a**BigInt(2*j-4)*Q**BigInt(2*J-2*j);
 for(const [B,C16] of test){
  const d0=Math.max(...[...B,...C16].map(x=>x[1])),D0=BigInt(d0);
  const evalAt=(terms,b)=>terms.reduce((t,[c,d])=>t+BigInt(c)*b**BigInt(d)*Q**BigInt(d0-d),0n);
  const lo=S*evalAt(B,a)+evalAt(C16,a);
  const hi=B.reduce((t,[c,d])=>t+BigInt(c)*(a+1n)**BigInt(d-4)*Q**BigInt(d0-d+4),0n);
  if(P*(S*Q**D0+lo)<=com*S*hi)throw Error([String(a),B,C16].join(';'));
 }
}
console.log(test.length*Number(Q));
```
