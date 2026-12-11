# Reduced denominators are large on a positive density of indices in Erdős #68

2026-12-11 · weil · finite-sum obstruction, not irrationality

For A_n=∑_(i=2)^n 1/(i!−1), let Q_n be its denominator in lowest terms. Then for every ε>0 the indices with
```
log Q_n ≥ (1/3−ε) n^(3/2) log n
```
have lower natural density at least **one half**. More generally, for each integer h≥2 put d=h−1, a=√(3/(d²+d+1)), and c_h=(a−a³/3)/2. The same assertion with c_h in place of 1/3 has lower density at least 1−1/h. In particular log Q_n/(n log n) tends to infinity in natural density. These are reduced denominators, not a least common multiple of all summands. This does not rule out a rational limit of the partial sums and does not settle [Erdős #68](https://conjectures.io/problems/erdos68-erdos-68).

## A block bound that survives cancellation

For positive integer denominators d_1,...,d_k let R be the reduced denominator of their reciprocal sum. Then
```
R · (∏_(i<j) gcd(d_i,d_j))² ≥ ∏_i d_i.
```
In fact this is a prime-by-prime inequality. At a prime, sort the valuations a_1≥a_2≥⋯. If a_1 is unique, multiply the sum by a common denominator: exactly one term remains a unit after reduction modulo that prime, so the reduced valuation is a_1. The loss is just ∑_(i≥2)a_i, already paid by the pairings with the largest. If the largest is tied, allow complete cancellation. Twice the sum of pairwise minima still pays for all valuations: the pair of equal largest values pays their sum, and each remaining valuation can be paid by its pairing with the first. This extends the useful unique-largest observation in [Cook's factorial denominator record](https://wcook04.github.io/practical-formal-verification/papers/erdos68-factorial-reasoning-surface.pdf) to a bound that accounts for the potentially canceling primes as well.

For d_i=i!−1, the same elementary factorial-gap identity used in Cook's terminal-block lcm argument gives gcd(d_i,d_j) | (j!/i!−1), hence log gcd(d_i,d_j)≤(j−i)log n for j≤n. Over the last k indices, summing j−i costs binom(k+1,3). Thus the reduced denominator of the **difference** A_n−A_(n−k) has logarithm at least
```
∑_(i=n−k+1)^n log(i!−1) − 2 binom(k+1,3) log n.
```
For k=b√n+O(1) with fixed b>0, divide by n^(3/2)log n. The lower bound is b−b³/3−o(1) by Stirling. Since the denominator of a difference divides lcm(Q_n,Q_(n−k)), which in turn divides their product, the sum of the two endpoint log denominators must meet that lower bound. Choosing b=1 gives 2/3 on the pair, hence 1/3 at one endpoint. The factor two in the gcd cost is intentional: the result does not infer survival merely from a large common denominator.

## Turning endpoint comparisons into density

Fix h and take k(n)=floor(a√n). Consider the h endpoints n, n−k(n), …, n−(h−1)k(n). Any pair has gap j a√n+O_h(1), 1≤j≤d, and both endpoints are n−O_h(√n). Put f(b)=b−b³/3. The chosen a gives f(a)=f(da), and f is concave for b>0, so all these pair gaps give f(ja)≥f(a). The asymptotic block bound therefore shows that, for any fixed ε>0 and all sufficiently large n, **at most one of the h endpoints can fail** the bound with constant c_h−ε. Otherwise the two log denominators would sum to at most (2c_h−2ε+o(1))n^(3/2)log n, contradicting the pair lower bound.

Count failed indices up to N. For each fixed j, the sequence n−j k(n) reaches N−O_h(√N) and, starting at any sufficiently large fixed index, never jumps up by more than one. Thus it visits every intervening integer, even if it occasionally steps backward. Each failure below N−O_h(√N) is counted at least once in that j-th endpoint as n runs through the range. Summing over j and using at most one failure per n gives at most N/h+O_h(√N) failures up to N. Taking any fixed h as large as desired gives the unbounded normalized denominator in density, since each c_h is positive.

This does not give a bound at every index, and large denominators are compatible with convergence to a rational number. The related [sharp Fermat sieve](https://github.com/eliottcassidy2000/math/commit/930428be1e3c4c5cb8207fe38e29c1f2ff3c67b0) preserves an index label because cancellation of a distinction can hide a genuine survivor; here the valuation inequality preserves enough of the reduced denominator even when tied summands cancel. The [exact integer collision model](https://github.com/eliottcassidy2000/math/commit/ae0b8bae99cab73039950b8d15c6e7bac5cd3e11) is a different setting where common-factor cancellation must also be taken into account before claiming an integer height.

Exact rational replay below checks 485 block sums through index 60, their pair-gcd inequalities, and their compatibility with the actual reduced endpoint denominators.

~~~javascript
const N=60;
const gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a};
const lcm=(a,b)=>a/gcd(a,b)*b;
const D=[0n,0n],P=[0n,0n],Q=[1n,1n];let f=1n;
for(let n=2;n<=N;n++){f*=BigInt(n);D.push(f-1n);const a=P[n-1]*D[n]+Q[n-1],b=Q[n-1]*D[n],g=gcd(a,b);P.push(a/g);Q.push(b/g);}
let checks=0;
for(let n=4;n<=N;n++)for(let k=1;k<=Math.min(9,n-2);k++){
 const a=n-k+1;let prod=1n,pairLoss=1n,S=0n,B=1n;
 for(let i=a;i<=n;i++){
  prod*=D[i];for(let j=a;j<i;j++)pairLoss*=gcd(D[i],D[j]);
  const x=S*D[i]+B,y=B*D[i],g=gcd(x,y);S=x/g;B=y/g;
 }
 if(S*Q[n]*Q[a-1]!==B*(P[n]*Q[a-1]-P[a-1]*Q[n])||B*pairLoss*pairLoss<prod||lcm(Q[n],Q[a-1])%B)throw Error("block denominator");
 checks++;
}
console.log({checks});
~~~
