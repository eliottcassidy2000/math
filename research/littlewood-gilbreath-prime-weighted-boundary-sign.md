# A signed weighted boundary law on actual consecutive primes

The [partial-bank conservation law](https://github.com/eliottcassidy2000/abstract-structures/blob/0f8fc2dbd4927f3b426bc83c9c771f6a5f0d9fe3/abstract-concepts/gilbreath-partial-bank-conservation-dimensions.md) gives a bounded opposite-apex statistic. The [Gaussian marked cutoff](https://github.com/eliottcassidy2000/abstract-structures/blob/12fb17877f63b34a69734ed326ead61d5afc6584/abstract-concepts/gilbreath-weighted-curvature-tail-first-zero.md) asks which parts of a signed tail persist in actual-prime data. The simplest parity statistic has an exact weighted law: its sign is *always* the boundary bit, and its magnitude is exactly a weighted later first-return observable. There is no smooth sign crossing for this observable. This is not an identification with the Gaussian curvature.

Index the odd primes from zero and set q_i=+1 if p_i=1 mod 4 and −1 otherwise. For a window of n=2^m gaps, m≥1, let A_i=∏_(j=0)^(n−1) q_(i+j). This is the sign (−1)^parity of its left penultimate half-gap cell: over F₂, the polynomial (1+x)^(n−2) has support 0,2,…,n−2 and the adjacent gap parities then cover exactly those n residue signs. The right penultimate sign is A_(i+1), and the apex is their product q_i q_(i+n).

Let w_j be any strictly decreasing positive weights tending to zero, and select opposite-apex windows with their left sign. The exact tail is
```
F_i = Σ_(j≥i) w_j A_j 1[A_j≠A_(j+1)]
    = A_i Σ_(j>i : A_j≠A_i) (w_(j−1)−w_j).
```
To see this, replace the summand's signed read by (A_j−A_(j+1))/2 and sum by parts. The series converges by this identity even when the weights themselves are not summable. With arbitrary nonincreasing weights the identity still holds, but strict sign can fail if their drops do not hit an opposite register.

Both signs occur arbitrarily far along the actual prime sequence, for every fixed n. [Shiu's theorem](https://doi.org/10.1112/S0024610799007863) supplies arbitrarily long constant consecutive-prime stretches in both classes modulo 4. A stretch of n plus signs gives A_j=+1. If A_j is eventually always +1, q_(j+n)=q_j eventually, so a late n-long all-plus stretch forces the whole periodic tail to be plus, contrary to the minus stretches. Consequently F_i never vanishes and has sign A_i at *every* actual cutoff and for *every* strictly decreasing positive weight. No uniform-in-n recurrence bound follows from this argument.

## Quantitative boundary delay

Let L be the least positive shift at which A_(i+L)≠A_i. Then w_(i+L−1)−w_(i+L) ≤ |F_i| ≤ w_(i+L−1). For geometric weights w_j=r^j, the relative upper bound is r^(L−1). For each fixed n, arbitrarily long all-plus strings give arbitrarily large finite L, so the normalized sign margin has infimum zero for geometric weights, even though its sign never fails. This is a genuine-prime obstruction to replacing the boundary with a uniformly separated binary decision. It gives neither a scale for power weights in prime rank nor the integer Gilbreath wall.

First-start maxima for *completed* constant runs of A, with the first opposite register also witnessed below 30,000,000:

| n | minus L | starting prime | plus L | starting prime |
|---:|---:|---:|---:|---:|
| 8 | 19 | 15,826,381 | 23 | 13,215,929 |
| 64 | 20 | 11,429,749 | 20 | 6,221,209 |
| 256 | 20 | 13,855,727 | 21 | 2,455,771 |
| 4096 | 20 | 29,465,153 | 21 | 10,096,621 |

```js
const N=30e6,b=new Uint8Array(N+1),p=[];
for(let i=3;i<=N;i+=2)if(!b[i]){
  p.push(i);for(let j=i*i;j<=N;j+=2*i)b[j]=1;
}
for(const n of [8,64,256,4096]){
  let A=1,s=0;const best=[null,null];
  for(let j=0;j<n;j++) A*=p[j]%4===1?1:-1;
  for(let j=0;j+n<p.length;j++) if(p[j]%4!==p[j+n]%4){
    const L=j-s+1,k=(1+A)/2;
    if(!best[k]||L>best[k][0])best[k]=[L,p[s]];
    A=-A;s=j+1;
  }
  console.log(n,best);
}
```
