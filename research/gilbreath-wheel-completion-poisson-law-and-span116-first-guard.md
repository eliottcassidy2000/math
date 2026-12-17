# Closing the last wheel holes: exact hazards, then a Poisson law

For the [span-116 near-preblocking search](https://github.com/eliottcassidy2000/math/blob/d71079102171d4544e5b6e946a94c7cf9c08981b/research/gauss-gilbreath-full-preblocking-phases-116-132-168.md), keep a specific partially guarded phase through 47 with just one unblocked even hole. **The next wheel prime is 53.** It can close the hole unless the physical hole offset belongs to the following named exceptions:
```
tape 1: 4,10,106,108
tape 2: 4,10,106,112
tape 3: 2,4,10,106,112.
```
With 53 available it succeeds on exactly **1/41** of the eligible extensions at 53. Without it, the first nonzero hazard is **1/47** at 59. In the uniform eligible wheel, the median first new guard prime is exactly **2099** when 53 is available and **2557** otherwise. These numbers are probabilities and medians of CRT extensions, **not** a guarantee that a least prime factor of a realized prime packet falls there.

The exceptions follow by taking collisions with the twelve marked positions at 53. There are twelve distinct marked residues at 53 in each tape, giving 53−12 eligible phases. At p≥59 the distinct half-offsets all lie in [0,58], so no further collision is possible. For one hole the survival factor is then (p−13)/(p−12). The replay checks the median by exact products of integers, which matters for the 2099 crossing.

## All unblocked holes beyond the collision range

Let B be a wheel cutoff above the half-offset span, let m be the number of mandatory marks and h the number of named unblocked holes after the fixed low-wheel phase. Sample uniformly at each new prime from the residues that preserve all marks. CRT makes these samples independent across primes. At p>B, each named hole occupies a distinct eligible residue among p−m choices. Thus a new prime hits **at most one hole**, and all unblocked holes have the same hazard at that prime. For P≥B let W be their surviving count. The exact factorial moments and completion probability are
```
E[(W)_r] = (h)_r product_(B<p≤P) (1−r/(p−m)),
Pr(W=0) = sum_(r=0)^h (−1)^r binom(h,r) product_(B<p≤P) (1−r/(p−m)).
```
This applies to the fixed low-wheel phase without comparing its relative abundance with other phases. It also makes the [distinct-veto negative association](https://github.com/eliottcassidy2000/math/blob/256b40bf4623d7e11b61ddb4ae7e8581eda41aad/research/gilbreath-bridge-wheel-negative-association-orbits.md) quantitative for the count, rather than treating survival bits as independent at each finite modulus.

## Local completion law as the cutoff grows

By [Mertens's prime reciprocal estimate](https://arxiv.org/abs/math/0504289), uniformly for P≥B and m=o(B), for each fixed r
```
product_(B<p≤P) (1−r/(p−m))
 = (log B/log P)^r [1+O_r(1/log B + (m+1)/B)].
```
Indeed the reciprocal-square contribution and replacing p−m by p are bounded by O_r((m+1)/B), and the remaining log sum is the prime harmonic increment. In particular for fixed h and `log P/log B→t≥1`, the full surviving count converges to Binomial(h,1/t). Equivalently the vector of individual first guard times becomes independent exponential after reparametrization by `log(log P/log B)`: for different time thresholds, multiply the factor with the number of named survival conditions still active at each prime.

For growing h→∞ and m=o(B), take `log P/log B=h e^x` with x fixed. The r-th factorial moment tends to e^(−rx) at every fixed r. Inclusion–exclusion and its alternating partial bounds then give `Pr(W=0)→exp(−e^(−x))` (the full surviving count tends to Poisson(e^(−x)) by the factorial-moment version). Thus the last guard has a **Gumbel fluctuation in log-log prime time**, centered at log h after subtracting log log B. This limit uses the exact physical no-double-hit register; it is not an asymptotic assumption about consecutive primes.

The bridge combines the [preblocking CRT ledger](https://github.com/eliottcassidy2000/math/blob/d71079102171d4544e5b6e946a94c7cf9c08981b/research/gauss-gilbreath-full-preblocking-phases-116-132-168.md), the [higher connected veto interactions](https://github.com/eliottcassidy2000/math/blob/5668eb1a7cec64df0c63803c05d250fb659d4be1/research/gilbreath-arbitrary-rank-synchronized-bridge-singular-series.md), and the [weighted endpoint local law](https://github.com/eliottcassidy2000/math/blob/03e37b81aba9a4fe70af5ce2fb12328fa9e95e42/research/collatz-first-hit-endpoint-budget-local-law.md). The new independent coordinate is prime, not hole; mark conditioning is performed before multiplying its local phases.

```js
const S=[[0,2,12,48,50,56,60,62,72,92,110,116],[0,6,18,48,50,56,60,66,78,92,110,116],[0,6,18,32,50,56,60,66,78,108,110,116]];
const want=[[4,10,106,108],[4,10,106,112],[2,4,10,106,112]];
for(let i=0;i<3;i++){
 const h=[];
 if(new Set(S[i].map(x=>x%53)).size!==12)throw Error("marked collision");
 for(let x=0;x<=116;x+=2)if(!S[i].includes(x)&&S[i].some(y=>(x-y)%53===0))h.push(x);
 if(h.join()!==want[i].join())throw Error("blocked by a mark");
}
const prime=p=>{for(let i=2;i*i<=p;i++)if(p%i===0)return false;return p>=2;};
function median(skip53){
 let nu=1n,de=1n;
 for(let p=53;p<3000;p+=2)if(prime(p)&&!(skip53&&p===53)){
  nu*=BigInt(p-13);de*=BigInt(p-12);
  if(2n*nu<=de)return p;
 }
}
if(median(false)!==2099||median(true)!==2557)throw Error("median");
```
