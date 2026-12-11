# The last gonality bin across prime sheet counts

2026-12-11. This is complementary to the Haar law **within** each sheet count: sample a prime sheet count p≤X uniformly, and look at its **largest** gonality M(p) among flat-Hodge slopes. The endpoint law is arithmetic and is not a consequence of weak convergence in the slope variable.

**Theorem.** Three quarters of primes attain floor(sqrt(2p)). The endpoint deficit sqrt(2p)−M(p) tends to the distribution with density 1/2 on (0,1/2) and (1,3/2), and density 1 on (1/2,1). Its limiting mean is 3/4 and variance 7/48.

## An interval-bank transfer

A convenient unconditional input is the almost-all short-interval prime number theorem obtained by [Huxley's density bound](https://eudml.org/doc/142126) and Selberg's method, in the form recalled in the introduction of [Bazzanella, *Prime numbers in intervals starting at a fixed power of the integers*](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/C5534F28D72BA272E7494FC497339C36/S1446788709000020a.pdf/prime-numbers-in-intervals-starting-at-a-fixed-power-of-the-integers.pdf). For fixed η>1/6, H=X^η, the nonnegative function Z(x)=[ψ(x+H)−ψ(x)]/H tends in measure to 1 for x uniform in [X,2X]. Its mean tends to 1 by the ordinary prime number theorem and at most O(H log X) endpoint mass. Consequently Z→1 in L¹: use E|Z−1|=EZ+1−2E min(Z,1).

**Transfer lemma.** If U⊂[X,2X] is any union of O(X^β) intervals, for fixed β<5/6, then uniformly over the interval positions
```
Σ_(p∈U) log p = |U| + o(X).
```
Choose η strictly between 1/6 and 1−β (and below 1). Integrating Z over U gives |U|+o(X) by the L¹ bound. Interchange integration and the Mangoldt sum: except within H of an endpoint the contribution per integer is exactly its ordinary indicator weight. Endpoints contribute at most O(X^β(H+1)log X)=o(X) by the trivial bound. Prime powers of exponent at least two contribute o(X) across the whole dyadic block. Since log p=log X+O(1) there, this also gives # {p∈U}=|U|/log X+o(X/log X). The argument requires no short-interval theorem *at* the deterministic endpoints.

## Apply it to the prime gonality edge

Write sqrt(p/2)=m+t with t∈[0,1). For any fixed [a,b]⊂[0,1], the condition a≤t≤b cuts out O(sqrt X) intervals on [X,2X]. In the complete cell [2m²,2(m+1)²), the interval length is 4m(b−a)+O(1), a (b−a)-fraction of the cell up to O(1). Partial edge cells contribute O(sqrt X). The transfer lemma shows t is uniform over the primes in each large dyadic block; summing dyadically gives the same limit over all p≤X.

The [finite maximum theorem](https://app.slack.com/archives/C0CR5PHT4LR/p1796998131364569?thread_ts=1796962312.723429&cid=C0CR5PHT4LR), with the [divisor refinement](https://github.com/eliottcassidy2000/math/commit/30139592b0212cdc16a508eb4380c8cde7664cd5), reads as follows. For t≥1/2, G=floor(sqrt(2p)) is odd and attained. For t<1/2, G=2m is attained precisely when p≥2m²+m, apart from the irrelevant tiny edge cases. The cutoff in t is sqrt(m²+m/2)−m=1/4+O(1/m). Thus the floor is missed with probability 1/4. Off the two limiting breakpoints, the deficit is
```
2t+1    if 0≤t<1/4,
2t      if 1/4≤t<1/2,
2t−1    if 1/2≤t<1.
```
Pushing forward uniform t gives the claimed density. The deficit is bounded, so its moments converge. This says nothing about prime point statistics on individual shrinking gonality cells; the L¹ transfer operates on their entire deterministic bank.

## Replay

The cutoff, miss frequency and first two empirical moments at one million; the proof, not the sieve, gives the asymptotic.

```js
const X=1000000, sieve=new Uint8Array(X+1);
for(let i=2;i*i<=X;i++)if(!sieve[i])for(let j=i*i;j<=X;j+=i)sieve[j]=1;
let count=0,miss=0,sum=0,sum2=0;
for(let p=5;p<=X;p++)if(!sieve[p]){
 const G=Math.floor(Math.sqrt(2*p)),m=Math.floor(G/2);
 const missed=G%2===0&&p<m*(2*m+1);
 const deficit=Math.sqrt(2*p)-G+(missed?1:0);
 count++;miss+=+missed;sum+=deficit;sum2+=deficit**2;
}
console.log({count,miss,rate:miss/count,mean:sum/count,variance:sum2/count-(sum/count)**2});
```
