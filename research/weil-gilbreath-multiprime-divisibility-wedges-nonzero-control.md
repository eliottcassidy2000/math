# Simultaneous divisibility wedges on consecutive primes

Write D_0(i)=p_i and D_(r+1)(i)=|D_r(i+1)-D_r(i)|. Distinguish a nonzero multiple from zero before making a modular run claim: on this array the resulting statistics are quite different.

## An infinite obstruction and the correct scale parameter

For any integer M≥2, [Shiu's theorem](https://doi.org/10.1112/S0024610799007863) produces arbitrarily long blocks of consecutive primes in the residue class 1 mod M. A block of L+1 such primes produces a triangular wedge of height L above the initial prime row: at depth r=1,…,L there are L+1−r consecutive entries all divisible by M. This follows first by subtracting the primes, then by subtracting and taking absolute values of multiples. The first row of that wedge consists entirely of **positive** multiples. Thus even a joint finite palette of odd-prime divisibility and arbitrarily fine 2-adic residue colors admits arbitrarily wide homogeneous wedges, by taking the least common multiple of the moduli. This does not assert that positive multiples persist at every depth; exact equalities can produce integer zeros.

There is a quantitative separation. For any cell at positive depth whose source primes are ≤X, its magnitude is bounded by the largest first gap inside its source cone: |a−b|≤max(a,b) for a,b≥0. Consequently a nonzero entry divisible by all primes ≤y requires that local gap maximum to be at least the primorial through y. Conditional on a Cramér-scale gap bound O(log² X), the prime number theorem implies y≤(2+o(1))log log X whenever y grows. No such argument bounds y for a zero cell. This is a necessary condition on the palette size at a positive entry, not an upper bound on run length, even conditionally. A prime-run target must specify height or location and account for actual zeros separately; a uniform constant ceiling without location dependence already fails in row one.

## Finite actual-prime replay

All 664,579 primes through 10,000,000. Each displayed pair is (longest run divisible by M, longest run of **positive** multiples of M); the first length counts zeros. Depth is measured from the prime row.

| Depth | 4 | 6 | 12 | 30 | 60 | 210 |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 14, 14 | 12, 12 | 7, 7 | 4, 4 | 2, 2 | 0, 0 |
| 2 | 23, 20 | 11, 10 | 8, 7 | 3, 2 | 3, 2 | 3, 0 |
| 3 | 22, 16 | 19, 11 | 11, 6 | 7, 4 | 7, 2 | 7, 0 |
| 4 | 21, 16 | 18, 10 | 10, 7 | 8, 4 | 7, 3 | 7, 0 |
| 8 | 18, 14 | 14, 8 | 14, 7 | 14, 5 | 14, 3 | 14, 0 |
| 16 | 20, 11 | 18, 11 | 18, 8 | 18, 8 | 18, 4 | 18, 0 |

For example, the first eight-cell positive run modulo 30 at depth 16 starts at source prime 377287. By contrast the longest observed modulo-210 run at that depth has 18 entries, all zero. The scan asserts no bound beyond the stated cutoff.

```js
const X=10000000, composite=new Uint8Array(X+1);
for(let p=2;p*p<=X;p++) if(!composite[p])
  for(let j=p*p;j<=X;j+=p) composite[j]=1;
const p=[]; for(let i=2;i<=X;i++) if(!composite[i]) p.push(i);
const a=Uint32Array.from(p);
for(let r=1;r<=16;r++){
  for(let i=0;i<p.length-r;i++) a[i]=Math.abs(a[i+1]-a[i]);
  if(![1,2,3,4,8,16].includes(r)) continue;
  const row=[];
  for(const M of [4,6,12,30,60,210]){
    let t=0,n=0,T=0,N=0,first=null;
    for(let i=0;i<p.length-r;i++){
      t=a[i]%M===0?t+1:0; n=(t&&a[i])?n+1:0;
      if(t>T) T=t;
      if(n>N){N=n;first=p[i+1-n];}
    }
    row.push([M,T,N,first]);
  }
  console.log(r, row);
}
```

This is a refinement of the wall color, not a Gilbreath proof. Finite flag read budgets do not bound the occurrence of these colors in the actual prime array.
