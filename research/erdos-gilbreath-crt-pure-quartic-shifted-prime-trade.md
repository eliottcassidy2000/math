# An actual shifted-prime trade seen first at fourth order

The [pure cubic prime trade](https://github.com/eliottcassidy2000/math/blob/10d49251ea1b6b7d3f6f49d09a4f226c7ba7c8bc/research/hadamard-gilbreath-crt-pure-cubic-prime-trades.md) has a pure quartic counterpart. Let L=185504 and k=169708. The two reciprocal weight lists are
```text
A: (1,16,17,32)/(kL)
B: (2,11,22,31)/(kL).
```
Every associated number p=27+kL/w is prime. In displayed order, the two lists of primes are
```text
31481512859, 1967594579, 1851853723, 983797303
15740756443, 2861955739, 1430977883, 1015532699
```
The two integer weight lists have the same first three power sums (66,1570,41778); their products are 8704 and 15004. Four slots per side are minimal: pad a shorter list to length three with zeros, then Newton's identities recover its entire multiset from the first three power sums. The identity itself comes from centering at 16.5: the offsets are ±15.5, ±0.5 and ±14.5, ±5.5, with equal sums of their squares. To locate the prime scales I sieved the eight forms 27+k(L/w) by small primes and tested the survivors; the final certificate uses trial division on every claimed prime.

## Exact order near the crossover

The first three elementary symmetric sums also agree. Consequently for any common background the score difference is *exactly*
```text
G(A)−G(B) = [4P1−64P2+256P4] · (−6300)/(kL)^4,
```
where P_j are the products over the common background only. There is no contribution of lower degrees or a Taylor remainder. To check the sign throughout a neighborhood of the crossover, put q=exp(−background mass). For weights at most 1/64 and q in [0.4,0.43], the product bounds from the [pair-transfer analysis](https://github.com/eliottcassidy2000/math/blob/0e8d121d811ff6e8ab68f9d4147d558b2ad40105/research/gilbreath-carrier-crt-sharp-reciprocal-budget.md) give P2/P1>=(24/25)q and P4/P1<=q³. Divide the bracket by 4P1. The upper bound 1−(384/25)q+64q³ increases on the indicated interval and is negative even at q=0.43. Thus A strictly wins throughout that neighborhood, provided the background avoids these eight traded primes.

```js
const A=[1,16,17,32],B=[2,11,22,31],k=169708,L=185504;
const sum=(X,j)=>X.reduce((s,w)=>s+w**j,0);
for(const j of [1,2,3])if(sum(A,j)!==sum(B,j))throw Error('moment');
if(sum(A,4)-sum(B,4)!==25200||A.reduce((a,b)=>a*b,1)-B.reduce((a,b)=>a*b,1)!==-6300)throw Error('quartic');
const prime=n=>{if(n<2||n%2===0)return n===2;for(let d=3;d*d<=n;d+=2)if(n%d===0)return false;return true;};
const P=[...A,...B].map(w=>{if(L%w!==0)throw Error('weight');return 27+k*(L/w);});
if(P.some(p=>!prime(p))||new Set(P).size!==8)throw Error('prime');
```

These are actual *selected* primes in a fixed-carrier comparison, not consecutive-prime gaps or competing maximizers. They show that even retaining the third moment cannot replace the fourth read in this model.
