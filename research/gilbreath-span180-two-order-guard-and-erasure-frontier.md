# The two span-180 witnesses trade guard count against guard height

The [two actual five-bit span-180 witnesses](https://github.com/eliottcassidy2000/math/blob/be6970c50fcdb824089821d5f0a0a62b6d0d18a8/research/littlewood-gilbreath-actual-span180-optimum-and-span324-all-phase-exclusion.md) have different optimal compositeness certificates. Hold parity fixed; for each unmarked odd value in the interval, a selected guard prime counts if it divides that value. Demand one divisor per hole for ordinary certification or two distinct divisors to tolerate one globally erased guard. Height is the maximum guard prime.

| Start | Distinct divisors per odd hole | Fewest guards | Least possible height | Count-optimal banks attaining least height |
|---:|---:|---:|---:|---:|
| 26,159,526,092,417 | 1 | **26** | 2,378,273 | 124,416 |
| 57,115,050,239,237 | 1 | 28 | **852,613** | 20,736 |
| 26,159,526,092,417 | 2 | **80** | **8,719,842,030,841** | 38,999,023,360,671,744 |
| 57,115,050,239,237 | 2 | 82 | 19,038,350,079,799 | 1,444,408,272,617,472 |

The earlier tape is cheaper in guard count. The later tape is cheaper in height **only without erasures**: the preference reverses when a single guard can be lost. These optimize certificates for two fixed witnesses, not a new prime-start census. Adopt the same trusted-parity convention as the [span-116 one-erasure census](https://github.com/eliottcassidy2000/math/blob/464224edc1fdd009bc56e0331a2693e0699dff64/research/gilbreath-span116-one-erasure-guard-pareto-census.md).

## Certificates and exact reduction

Ordinary count lower bounds have pairwise-coprime packing certificates. The offsets below are unmarked odd values (even offsets from the odd start). In each line the shifted integers have pairwise gcd one; hence each needs its own prime.
```
6 14 26 40 44 50 54 56 60 72 84 96 104 110 114 116 120 126 132 134 146 152 156 158 164 170
6 14 20 22 30 36 42 44 50 56 60 68 72 74 96 104 120 122 126 132 134 144 146 152 156 162 170 174
```
For general demand d, partition the factors of every hole into *shared* factors (occur at least twice in the interval) and private factors. There are only 19 and 18 shared guards in the two cases. A fixed shared subset S leaves a demand k_i=max(0,d−|S∩factors(i)|) at hole i. If possible at all, the least remaining cost is the sum of k_i, since private guards cannot be used at another hole. The count of completions is the product of binomial(|private(i)|,k_i). Height H is forced to be at least the largest d-th smallest factor across all holes; taking all factors up to H proves this height achievable. Count optima coexist with this height here: every shared factor is at most 180, and any private guard in a count optimum can be exchanged for a smaller available private factor without affecting any other hole. Equivalently, filter each private list at H when counting completions. Without the height cap the ordinary counts are 63,700,992 and 322,486,272; at demand two all count optima already obey the minimum height.

## Reproduction in JavaScript

Use exact integer factorization of the two intervals, e.g. sieve trial divisors through 7,560,000 (above the square roots). All values are within integer precision; use BigInt for counts. The core enumeration below takes a row list of distinct sorted prime factors, with one row per omitted odd offset. For reference the marked offsets are
```
[0,2,12,20,86,90,92,102,174,176,180]
[0,2,12,84,86,90,92,102,110,176,180]
```
```js
function guardOpt(factors, d) {
  const freq = new Map;
  for (const f of factors) for (const p of f) freq.set(p, (freq.get(p)||0)+1);
  const S=[...freq.keys()].filter(p=>freq.get(p)>1);
  const R=factors.map(f=>[
    f.filter(p=>freq.get(p)>1).reduce((m,p)=>m|(1<<S.indexOf(p)),0),
    f.filter(p=>freq.get(p)===1)
  ]);
  const H=Math.max(...factors.map(f=>f[d-1]));
  const pop=new Uint8Array(1<<S.length);
  for(let m=1;m<pop.length;m++)pop[m]=pop[m>>1]+(m&1);
  const b=(n,k)=>k===0?1n:k===1?BigInt(n):BigInt(n*(n-1)/2);
  let best=Infinity, count=0n, capped=0n;
  for(let m=0;m<pop.length;m++){
    let cost=pop[m], w=1n, v=1n;
    for(const [s,a] of R){
      const k=Math.max(0,d-pop[m&s]);
      if(k>a.length){cost=Infinity;break;}
      cost+=k;
      if(cost>best)break;
      w*=b(a.length,k);
      v*=b(a.filter(p=>p<=H).length,k);
    }
    if(!Number.isFinite(cost)||cost>best)continue;
    if(cost<best){best=cost;count=0n;capped=0n;}
    count+=w;capped+=v;
  }
  return [best,H,count,capped];
}
```
These guard counts say how much evidence certifies known intervals; they neither limit starts of future span-324 witnesses nor constrain the leading Gilbreath column.
