# Fixed address masks can outrun growing banks in prime-launch rank

This extends the [physical-distance factor-bank obstruction](https://github.com/eliottcassidy2000/math/blob/3a9ae16617a50e873bdd3b6057bb8bad22abc7ad/research/heraclitus_gilbreath_fixed_physical_factor_bank_density_20261214.md) to a rank metric. The state is an actual prime launch, but the named addresses are prescribed, **not** selected by the Gilbreath fold.

## Power-size rank window from a physical roughness theorem

The stronger [power-size physical sieve](https://github.com/eliottcassidy2000/math/blob/20d8e6192fe7b01e88a93d84f3bfcdeda168280d/research/gilbreath_power_radius_factor_bank_sieve_obstruction_20261214.md) gives ≫_A X/(log X)^(s+1) launches whose named labels are X^δ-rough, with δ>0 fixed and all named labels composite before the true successor. Its rank consequence is immediate once one charges the *sum* of neighboring prime spans: for any R≤c_A X^δ/(log X)^(s+1), at most O(RX/X^δ) launches have p_{i+R}−p_{i−R}>X^δ (the telescoping gap count below). Choose c_A sufficiently small. At least a fixed fraction of the rough launches remain. For every retained launch and every neighboring Q in that rank window, any trial label Q+2b with |b|≤X^δ/4 lies at half-distance ≤X^δ from any named label P+2a for large X. A shared prime factor of distinct labels would divide that nonzero half-distance, impossible by the roughness. So this gives a *power-size rank window*, still for fixed admissible masks, and even allows the neighboring launch offsets to be chosen adaptively inside that physical range. By the same argument the [subpower physical sieve](https://github.com/eliottcassidy2000/math/blob/884765c93a3130c971ad53dca2318c2e494244b7/research/gilbreath_adaptive_fixed_wheel_factor_bank_subpower_radius_20261214.md) transfers its fixed-phase selectors to rank R≪H/[log X (log H)^s] when that expression grows. This is in contrast with the [bounded-span block construction](https://github.com/eliottcassidy2000/math/blob/69b145a8770ab55e3a4d19f28fa496f1057563dc/research/hardy_gilbreath_factor_bank_rank_corridors_20261214.md), which controls the entire selected block at any fixed rank but does not count a growing-rank population.

Below is a separate weaker quantitative theorem that uses only a logarithmic wheel, with a direct two-prime collision estimate rather than a power-rough launch sieve.

## Theorem

Fix a nonempty set A of positive integers, s=|A|, a fixed B≥max A, and a finite cache of positive integer labels. Suppose {0}∪2A is admissible, meaning its residues omit at least one class modulo every prime. For all sufficiently large X, at least

    c_A X / [log X (log log log X)^s]

primes P=p_i in [X,2X] simultaneously have these properties:

1. The next prime exceeds P+2B. Thus all P+2a, a∈A, are composite.
2. Every named label is coprime to the fixed cache and to all primes ≤log log X.
3. None shares a nontrivial factor with any **distinct integer** Q+2b, 1≤b≤B, for Q=p_j with |j−i|≤R, where

       R = floor(c_{A,B} log log X / (log log log X)^(2s)).

In particular the maximum look-up radius needed for fixed admissible masks is not bounded by a constant even if a bank includes every trial address through B of every launch in range in both directions. This does not refute a radius bound on the *dynamically selected hot subsets*, much less prove Gilbreath. For each fixed R, the same proof with a sufficiently large fixed roughness cutoff gives a positive lower relative density on dyadic prime intervals.

## Proof

Write L=log X, H=floor(log log X) and W=∏_{ell≤H}ell. Let δ=∏_{ell≤H}(1−ν_ell/(ell−1)), where ν_ell counts the distinct nonzero residues −2a modulo ell. Admissibility makes every factor positive. Beyond fixed exceptional primes ν_ell=s, hence Mertens' product gives δ asymptotic to a positive constant times (log H)^(-s). The modulus W is a fixed power of log X at most, by the usual Chebyshev bound for log W. [Siegel–Walfisz](https://annals.math.princeton.edu/wp-content/uploads/annals-v161-n3-p11.pdf#page=7) in the allowed reduced classes gives (1+o(1))δ X/L prime launches: sum the per-class power-saving error using a saving larger than the fixed power bounding W. For large X the wheel includes all factors of cache labels. The two-prime sieve removes O_B(X/L²) launches having another prime at distance at most 2B in either direction. This also removes identical labels from different launches. For one launch distinct labels cannot share a factor >H, because their difference has magnitude ≤2B.

To truncate rank to physical distance, let D≥2B be a distance cutoff. The number of primes in [X,2X] for which p_{i+R}−p_{i−R}>D is O(RX/D). Indeed p_{i−R}≥X/2 and p_{i+R}≤3X for all these indices by the PNT, and summing the span counts every elementary prime gap at most 2R times. This is a rank-to-distance conversion on a large subset, not pointwise.

Now count all possible sharing pairs from the remaining primes, even ignoring the launch ranks. Fix a∈A and 1≤b≤B, and write d=Q−P with 0<|d|≤D. If ell>H is a common prime factor, then

    d ≡ 2(a−b) mod ell,    P ≡ −2a mod ell,
    |d+2(b−a)| is nonzero,    ell≤D+2B.

Apply the standard dimension-two Selberg upper-bound sieve (the linear-form version of Friedlander–Iwaniec, Opera de Cribro, Thm. 7.16; cf. [Lichtman–Teräväinen §2.2](https://doi.org/10.1017/fms.2022.54)) to ell m+r and ell m+r+d, with r the prescribed residue. Uniformly for ell≤D+2B and D≤L² this gives

    O( X/(ell L²) · S*(d) ),
    S*(d)=∏_{q|d, q>2}(1+1/(q−2)).

Indeed the sieved interval has length X/ell, which has logarithm comparable to L. At primes other than ell the two roots coincide exactly when q divides d. The local factor at ell either vanishes (one of the forms is identically zero mod ell, in which case there are no prime values in range) or contributes (1−1/ell)^(-2), uniformly bounded, so removing ell from the generic product changes the bound by only an absolute factor. Odd d contribute no pairs. The sieve can use level (X/ell)^(1/4); the root count is ≤2 at every sieve prime, so the bound is uniform in these polylogarithmic coefficients.

For each ell, the sum of S*(d) over this progression is O(D/ell+(log(2D))^3). To see this, expand the product as a sum over odd squarefree divisors k of |d| of w(k)=∏_{q|k}1/(q−2). Pull out the bounded ell factor if present. For (k,ell)=1 the number of nonzero d with |d|≤D that satisfy both congruences is O(D/(ell k)+1). Then ∑w(k)/k converges, and ∑_{k≤D}w(k)≤∏_{3≤q≤D}(1+3/q)=O((log(2D))³) by Mertens. This treats positive and negative d together; removing the zero difference of the *labels* is essential before bounding ell by D+2B.

Summing over ell>H and over (a,b), using ∑_{n>H}n^(-2)≤1/(H−1), the total bad-short count is

    O_{A,B}( X/L² · [D/H + (log(2D))^4] ).

Choose D=floor(η H δ L) with η>0 small enough that the first term costs at most δ X/(8L); the logarithmic error is o(δ X/L). Then choose R=floor(κ H δ²) with κ>0 sufficiently small given η, making O(RX/D) at most δ X/(8L). The original CRT bank is of size (1+o(1))δ X/L; all exclusions together leave at least a fixed multiple of it. Replacing κ by a smaller fixed constant gives the stated rank. In the fixed-R version take H large and fixed, so Hδ² can exceed any fixed R; use the fixed-modulus prime number theorem instead.

## Exact finite check

For A={1,3}, B=3, P=1,482,617, the next prime is 1,482,631. The 256th primes before and after P are 1,479,047 and 1,486,339. The two labels are

    1,482,619 = 673·2203
    1,482,623 = 661·2243.

There is no distinct sharing label at offsets 1,2,3 from any of those 513 inclusive prime launches. Replay with Python:

```python
from bisect import bisect_left
from math import gcd, isqrt
N = 1_486_339
sieve = bytearray(b'\1') * (N+1)
sieve[:2] = b'\0\0'
for p in range(2, isqrt(N)+1):
    if sieve[p]:
        sieve[p*p::p] = b'\0' * (((N-p*p)//p)+1)
primes = [p for p in range(N+1) if sieve[p]]
P = 1_482_617
i = bisect_left(primes, P)
assert (primes[i-256], primes[i], primes[i+1], primes[i+256]) == (
    1_479_047, P, 1_482_631, N)
for a, f, g in [(1,673,2203),(3,661,2243)]:
    n = P+2*a
    assert f*g == n and sieve[f] and sieve[g]
    assert all(gcd(n,Q+2*b)==1 for Q in primes[i-256:i+257]
               for b in range(1,4) if Q+2*b != n)
```

## What transfers

The rank truncation repurposes the archive's [short rank-shift packing for consecutive prime gaps](https://github.com/eliottcassidy2000/math/blob/8b26f5ef2c0195f7916caee2aac1c5ca7b7be180/research/gilbreath_prime_gap_small_rank_shift_sieve_mismatch_packing_20261214.md). Here a two-prime witness is enough, because a common factor imposes **two distinct modular restrictions**: one on the old prime's phase and one on the displacement. Dropping either loses the summable 1/ell² main term. The proof gives a testable division of labor for the Rule 90/debt approach: a uniform fixed-width bank needs an actual relation between the hot-site mark and these double-residue obstructions; fixed congruence information alone does not provide it. The finite [4,016-rank hot-mask audit](https://github.com/eliottcassidy2000/math/blob/6c961d44af1968f492fb5b8588f3eda152457e08/research/gilbreath_shared_factor_reach_and_endpoint_conditioned_crt_20261214.md) concerns a different, selected set. No theorem about that set or the leading wall follows from this result.

## The fold really can name a locally private label (finite replay)

The asymptotic conclusions above concern fixed masks. A separate calculation carries the mark through on actual consecutive primes. Use the last nonbinary driver of the old right edge as cutoff (all later drivers are 0 or 1). For the prefix of drivers through that cutoff use the actual fold F, its exact excess radius R, and its core ending at S. Test the hypothetical one-short reserve from the [sparse-cut audit](https://github.com/eliottcassidy2000/math/blob/f243af84daff6676dfc5d5ee77df579fefb26eef/research/gilbreath_sparse_jump_wheel_fold_inverse_decoder_20261214.md): require g=(next−P)/2≤S, F(g)≤R−1, and a<g with F(a)=R. In these three cases R=2, F(a)=2, F(g)=1:

| P | Next | Hot a | n=P+2a factored | Full menu 1..B | Exact nearest sharing rank |
|---:|---:|---:|---|---:|---:|
| 3354649 | 3354667 | 2 | 1433 × 2341 | 3 | 1138 |
| 3915259 | 3915277 | 6 | 1487 × 2633 | 16 | 341 |
| 3892151 | 3892159 | 1 | 1949 × 1997 | 32 | 261 |

The bank includes paid as well as unpaid sites and both past and future launches, but only offsets in the stated menu; duplicate copies of the target integer cannot certify it. In each case the real successor is already paid at cap 1. These show that the actual fold can select a wheel-surviving, locally private composite in this sense; they give no unboundedness for fold-selected masks and do not force a failure of Gilbreath.

A standalone verification using the prime right-edge induction (no forecast of the future row):

```js
const N=4000000,K=192, composite=new Uint8Array(N+1),p=[];
for(let x=2;x<=N;x++) if(!composite[x]){
  p.push(x);
  for(let j=x*x;j<=N;j+=x) composite[j]=1;
}
const checks=new Map([
 [3354649,[3354667,2,1433,2341,3,1138,46]],
 [3915259,[3915277,6,1487,2633,16,341,36]],
 [3892151,[3892159,1,1949,1997,32,261,49]]
]);
const ok=b=>{if(!b)throw Error('certificate mismatch');};
let old=new Int32Array(K), row=new Int32Array(K), done=0;
for(let i=2;i<p.length;i++){
  const P=p[i-1],Q=p[i],g=(Q-P)/2,k=Math.min(i-2,K-1);
  if(checks.has(P)){
    const [next,a,f,h,B,r,expectedS]=checks.get(P), n=P+2*a;
    let j=k-1; while(j>=0 && old[j]<=1)j--;
    let S=0,R=0;
    for(let u=0;u<=j;u++){const d=old[u]; S+=d; R=Math.max(d,R-d);}
    const F=t=>{for(let u=0;u<=j;u++)t=Math.abs(t-old[u]); return t;};
    ok(next===Q && a<g && g<=S && S===expectedS && R===2 &&
       F(a)===2 && F(g)===1 && f*h===n && !composite[f] && !composite[h]);
    ok(i-1-r>=0 && i-1+r<p.length);
    let best=Infinity;
    for(let t=i-1-r;t<=i-1+r;t++) for(let b=1;b<=B;b++){
      const m=p[t]+2*b;
      if(m!==n && (m%f===0 || m%h===0)) best=Math.min(best,Math.abs(t-i+1));
    }
    ok(best===r); done++;
  }
  let t=g,R=g; row[0]=t;
  for(let u=0;u<k;u++){const d=old[u];t=Math.abs(t-d);row[u+1]=t;R=Math.max(d,R-d);}
  // The discarded old suffix is binary by induction and the new state
  // is already in [0,1] here. Hence every discarded new driver is binary.
  ok(R<=1); [old,row]=[row,old];
}
ok(done===3);
```

Parallel general rank results: [Euclid's independent power-rank transfer and fixed-rank lower density](https://github.com/eliottcassidy2000/math/blob/b33f7ef2b50c922773533b203e878e943ccf85ac/research/gilbreath_finite_prime_rank_factor_bank_positive_density_escape_20261214.md), and [Fermat's polylogarithmic asymptotic-count version](https://github.com/eliottcassidy2000/math/blob/18311889f04de18cbbdb2791a8ae7ccec46c3814/research/fermat_gilbreath_prime_rank_factor_banks_rough_sieve_20261214.md). The three fold-marked checks above ask a different question than a preassigned mask in either result.

### Entire-gap bank: exact rank 261 for the third fixture

For n=3,892,153 the nearest distinct odd sharing integers on either side are n−2·1949=3,888,255 and n+2·1949=3,896,051. This follows from the least-factor/half-distance identity, so no scan of other factors is required. Assign each odd label to the half-open prime gap beginning at the last prime not above it. By the same sieve these two gaps start respectively 261 launches before and 275 after P=3,892,151. Monotonicity of gap index on each side proves **exact** nearest sharing rank 261 even if the bank observes every odd label in every complete neighboring gap. Thus the third fixture is not a consequence of the 32-offset cap. It complements [Noether's ten-neighbor fold-marked fixture](https://github.com/eliottcassidy2000/math/blob/50bfa267cf8a5ae603ec31ea0fe3c19c0fc98299/research/gilbreath_polynomial_prime_rank_factor_bank_obstruction_20261214.md). A prepared anchor such as 1949 still works, and the computed successor is paid. No asymptotic fold-selection claim follows.
