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

## Partial arithmetic bounds: period 960 is also excluded

An elementary scan of candidate primes p≡1 mod d through 2,000,000 sharpens the capacity to **40 at period 480** and **155 at period 960**. The scan divides those explicit cyclotomic values only by the displayed small candidate primes; a residual factor, if any, is at least 2,000,001 if its prime has exact order d. No claim of complete factorization is needed. The lower bounds on remaining phases are then **52 and 78** at period 480, and **29 and 81** at period 960. At 1920 it gives **at least 27** holes at N+4 but is inconclusive for N−2. These counts are worst-case coverage bounds, not exact remaining deficits.

```js
const L=2000000,P=new Uint8Array(L+1).fill(1);P[0]=P[1]=0;
for(let p=2;p*p<=L;p++)if(P[p])for(let j=p*p;j<=L;j+=p)P[j]=0;
const values=new Map([[1,1n]]);
function value(d){
 if(values.has(d))return values.get(d);
 let x=(1n<<BigInt(d))-1n;
 for(let j=1;j<d;j++)if(d%j===0)x/=value(j);
 values.set(d,x);return x;
}
function capacity(T){
 let total=0;
 for(let d=2;d<=T;d++)if(T%d===0&&240%d!==0){
  let count=0,x=value(d);
  for(let p=d+1;p<=L;p+=d)if(P[p]&&x%BigInt(p)===0n){
   count++;
   while(x%BigInt(p)===0n)x/=BigInt(p);
  }
  for(let q=BigInt(L+1);q<=x;q*=BigInt(L+1))count++;
  total+=count*(T/d);
 }
 return total;
}
const rows=[480,960,1920].map(T=>[T,capacity(T)]);
if(String(rows)!=="480,40,960,155,1920,445")throw Error("capacity replay");
```

## Marked projection closes both third targets at 1920

Let H be the unguarded set on the 240-clock *before* placing the two spare old guards. Let E be the maximum number those two can cover, as in Hardy's nested/disjoint test. Write M_g(H) for the largest occupancy of one residue mod g in H. For a new guard of order d, put g=gcd(d,240). Its single phase covers at most M_g(H)·1920/lcm(d,240) lifted holes. Using H rather than the smaller set after the two spare guards only overestimates coverage.

At period 1920, the upper bounds from the previous scan combine by g=16,48,80,240 to weights 11,20,36,72. To obtain the weights in a short replay, inside `capacity` add `count*T*g/(240*d)` to the bucket indexed by g for each new order d, instead of accumulating `count*(T/d)` in one total. (The missing factor of 240/g is the maximum fiber occupancy before the board is marked.) Thus a valid lower bound on remaining 1920 phases is
```text
8·(|H|−E) − 11·M_16(H) − 20·M_48(H) − 36·M_80(H) − 72 .
```
The last term uses M_240≤1. In Hardy's replay, keep three extra hole histograms of lengths 16, 48, 80 alongside C and E, and replace `const v=raw-extra;` with this expression, using raw for |H| and extra for E. Over all 69,120 origin pairs, the expression has minimum **56 at N−2** and **171 at N+4**, each attained as a lower-bound score on 32 boards. These are *not* claims of exactly that many physical holes on those boards. The previous unmarked capacity test missed the N−2 obstruction at this period because it credited every guard with a full residue class before checking where the real holes sit.

### Other refinements with the same projection

The weight formula for general T divisible by 240 is unchanged except for the factor T/240 in the demand term. Replacing the histogram lengths and weights in the same replay gives these minima over the 69,120 boards:

| Period T | Weights g:weight | Untouched at N−2 (at least) | Untouched at N+4 (at least) |
|---|---|---:|---:|
| 480 | 16:1, 48:2, 80:3, 240:6 | 64 | 91 |
| 960 | 16:4, 48:7, 80:12, 240:24 | 76 | 132 |
| 1200 | 5:2, 10:2, 15:2, 20:3, 30:1, 40:4, 60:4, 80:8, 120:7, 240:15 | 43 | 94 |
| 1920 | 16:11, 48:20, 80:36, 240:72 | 56 | 171 |

Thus a five-fold lift is also insufficient, despite its different residue geometry. The same bound is inconclusive for period 720 or 1440 at either target; a nonpositive lower bound does not establish a cover.
