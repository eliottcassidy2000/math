# Doubling the clock cannot repair the certified third-target deficit

Keep the independently translated fixed 19-prime pair templates and ordering in [Hardy's third-target calculation](https://github.com/eliottcassidy2000/math/blob/07b5a15e7e549af0e7a7f28461812225bbbb2fad/research/hardy-brier240-third-obstinate-target-defect.md). That calculation permits both spare period-240 primes and leaves at least 46 phases at N−2 or 59 at N+4. On the doubled clock they leave at least 92 or 118 phases, respectively. Now allow *all* previously unavailable primes whose doubling order divides 480. They can cover at most **69** phases in total. Thus at least **23** lifted phases at N−2 and **49** at N+4 remain, even allowing independent best phases for the new primes and optimizing the old spare placements. This is a capacity obstruction, not a sharp count of the remaining holes, and not a statement about obstinate triples without these constraints.

For a new prime p, d=ord_p(2) divides 480 but not 240, so d is one of 32, 96, 160, 480. Each prime of exact order d divides Φ_d(2): in the product of cyclotomic factors of 2^d−1 it cannot divide any factor indexed by a proper divisor of d. Also p≡1 mod d. A product of the smallest eligible primes already exceeds Φ_d(2) at the following thresholds.

| d | Φ_d(2) | Number in first excessive product | Maximum eligible exact-order primes | Upper bound on phases covered |
|---|---:|---:|---:|---:|
| 32 | 65537 | 3 | 2 | 30 |
| 96 | 4294901761 | 4 | 3 | 15 |
| 160 | 18446462603027742721 | 6 | 5 | 15 |
| 480 | 340287559217795789346736497750236528641 | 10 | 9 | 9 |

An additive guard with order d covers at most one residue mod d, i.e. at most 480/d phases. The table does not assume that the listed eligible primes have exact order or actually divide the cyclotomic factor; allowing all of them only weakens the upper bound. The overlap across different orders can only reduce coverage.

## Replay without a factorization

```js
const y=65536n;
const rows=[
 [32,y+1n,3],[96,y*y-y+1n,4],[160,y**4n-y**3n+y*y-y+1n,6],
 [480,y**8n+y**7n-y**5n-y**4n-y**3n+y+1n,10]
];
function prime(n){for(let j=2;j*j<=n;j++)if(n%j===0)return false;return n>1;}
let capacity=0;
for(const [d,phi,threshold] of rows){
  let P=1n,k=0;
  for(let m=1;k<threshold;m++){
    const p=d*m+1;
    if(prime(p)){P*=BigInt(p);k++;}
  }
  if(P<=phi)throw Error("capacity certificate");
  capacity+=(threshold-1)*(480/d);
}
if(capacity!==69)throw Error("total");
console.log([2*46-capacity,2*59-capacity]);
```

In general, if the clock grows from T to T′ divisible by T, a guard of order d meets a given old hole r only when their marks agree modulo gcd(T,d), and then covers a fraction gcd(T,d)/d of its fiber. The aggregate cyclotomic budget here already fails before requiring those incidences to line up.
