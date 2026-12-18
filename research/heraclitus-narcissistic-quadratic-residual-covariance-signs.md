# After removing the five-phase, three residual covariance classes really can flip

Let C(t) be the shifted quadratic sieve correlation in the [five-phase covariance law](https://github.com/eliottcassidy2000/math/blob/fa50b80a208a840a1c7fa1a6e96ad93bedeeef68/research/narcissistic-quadratic-normalized-series-five-phase-covariance.md) for the even-base Armstrong chart f(x)=4x²+1. That law gives the sign of C(t)−1 from the prime 5. Here instead condition out the 5-wheel, asking for the sign of R(t)−1 where R(t)=C(t)/C_5(t). Equivalently, compute the correlation of the two phase corrections after dividing the local 5-factor out of each. The same finite-wheel mean argument as in the source identifies this residual product.

Write W_p(t)=6,4,1,0 according as t is zero, t²≡−1, t²≡−4, or none, modulo the split prime p. The residual factor at p is 1+(pW_p−16)/(p−2)^4. The next two split primes give the following **exact** sign table. A ± entry means both signs occur on sets of positive natural density in **every** indicated residue pair, not just somewhere in the aggregated class.
```
                  W_17(t)
W_13(t)        6    4    1    0
     6         +    +    +    +
     4         +    +    +    +
     1         +    +    ±    ±
     0         +    ±    −    −
```
In the three mixed cells (1,1), (1,0), (0,4), sample (negative,positive) lags are respectively (42,348), (3,6994887), and (4,123). The prime 13 is not a replacement single-prime sign rule.

## Exact table, positive density, and no tie mass

For p>401 the product of any choices is bounded below by 1−16/(3·399³), and above by 1/(1−3/399²): sum the pointwise negative minima or positive maxima using the integral test and use exp(u)≤(1−u)^−1 for 0≤u<1. Between 29 and 401, the factors are increasing in W, and both W=0 and W=6 occur at every split prime. Use all minima or all maxima in that range. Comparing the resulting rational endpoints gives the table: in a mixed cell, the low extremal prefix stays below one even with the upper tail bound, and the high one stays above even with the lower tail bound. CRT puts either prefix into every exact mod-13 and mod-17 residue pair in a cell, making its sign permanent on an entire progression.

All sign classes also have well-defined natural densities, with a zero-density tie class. The random CRT model takes independent uniform residues at the split primes, and the infinite log product converges uniformly over all residue choices, since its factors differ from one by O(p^−3). Thus the empirical distributions over t converge against every continuous test to the random model, including when the first two residues are fixed.

To see the limit has no atoms, drop those finitely many fixed primes and let q_p=5/p be the chance of W_p>0. Sample each coordinate in two stages: with probability 2q_p make it eligible for a fair coin that chooses between the minimum and a positive increment, and otherwise set it to the minimum. Conditional on eligibility, independently choose the size of the positive increment from the actual law given W_p>0. There are almost surely infinitely many eligible primes: ∑_(p≡1 mod 4)1/p diverges. This last fact also follows directly by subtracting the bounded signed prime sum from the divergent full prime sum in Euler logs as s→1: L(s,χ_4) has a nonzero limit π/4 from the alternating series and the prime-power terms are bounded. With eligibility and increments fixed, freeze all fair choices except any N eligible coins. A fixed target sum can occur only on an antichain of subsets because all increments are strictly positive. Its probability is at most 2^−N binom(N,floor(N/2)) by Sperner, tending to zero. This excludes atoms of the log product and lets the continuous-test limit determine sign frequencies. It does not give a prime-pair asymptotic.

## Replay using integer ratios only

```js
const prime=p=>{for(let d=2;d*d<=p;d++)if(p%d===0)return false;return true;};
const P=[];for(let p=29;p<=401;p+=4)if(prime(p))P.push(p);
const f=(p,w)=>{const q=BigInt(p-2)**4n;return [q+BigInt(p*w-16),q];};
const mul=([a,b],[c,d])=>[a*c,b*d], one=[1n,1n];
const cmp=([a,b])=>a>b?1:a<b?-1:0;
const lo=P.map(p=>f(p,0)).reduce(mul,one), hi=P.map(p=>f(p,6)).reduce(mul,one);
const M=3n*399n**3n, L=[M-16n,M], U=[399n**2n,399n**2n-3n];
const row=[6,4,1,0], R=row.map(a=>row.map(b=>{
 const h=mul(f(13,a),f(17,b)),x=mul(h,lo),y=mul(h,hi);
 if(cmp(mul(x,L))>0)return "+"; if(cmp(mul(y,U))<0)return "-";
 if(cmp(mul(x,U))<0&&cmp(mul(y,L))>0)return "±";throw Error("bounds");
}).join(""));
if(R.join()!=="++++,++++,++±±,+±--")throw Error("table");
const w=(p,t)=>{const u=t%p;return u===0?6:(u*u+1)%p===0?4:(u*u+4)%p===0?1:0;};
const all=[13,17,...P];
for(const [a,b,n,y] of [[1,1,42,348],[1,0,3,6994887],[0,4,4,123]])for(const [t,T,s] of [[n,U,-1],[y,L,1]]){
 if(w(13,t)!==a||w(17,t)!==b||cmp(mul(all.map(p=>f(p,w(p,t))).reduce(mul,one),T))!==s)
 throw Error("witness");
}
```
