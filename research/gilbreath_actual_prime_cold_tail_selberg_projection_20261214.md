# A weighted Selberg square extends the actual-prime cold-run rarity scale

Let L=log X, k=floor(6L/(25 log L)). The number of starts at *actual consecutive primes* in [X,2X] of k−2 successive full-gap changes of magnitude 2 is
    O(X exp(−k/4)).
There is no first-gap cap. The denominator 25/6≈4.167 replaces 11 at the same exponent per step in [Hardy’s unordered Bonferroni bound](https://github.com/eliottcassidy2000/math/blob/12259757f74efbf628bc80787b2946a2a591af07/research/hardy_gilbreath_larger_near_logarithmic_cold_sieve_scale_20261214.md), and allows a longer run than [the 1/5 endpoint with a weaker decay](https://github.com/eliottcassidy2000/math/blob/0be8210ec92aade0a50d17aa78d0b2c501cab677/research/heraclitus_gilbreath_cold_run_optimized_bonferroni_constants_20261214.md). This is still a rarity bound, not a maximum run length or wall proof.

## The degree cutoff is a logarithmic divisor budget

Fix any strictly increasing offsets h_0,…,h_(k−1), let ν_p be their number of residue classes modulo p and q_p=ν_p/p for primes z<p≤y, with z>k. Let I_p be the indicator that a starting label falls into one of the forbidden classes at p. In the auxiliary product probability space the I_p are independent Bernoulli(q_p), solely for computing the CRT main term. For squarefree d supported on these primes set
    w(d)=∏_(p|d) q_p/(1−q_p),  W(D)=∑_(d≤D) w(d).
Define
    Q = W(D)^−1 ∑_(d≤D) ∏_(p|d) (q_p−I_p)/(1−q_p).
When all forbidden classes are avoided, Q=1, so Q² is a pointwise upper bound for the zero-hit indicator. Distinct d monomials in centered variables are orthogonal in the product measure, with squared norms w(d); consequently the exact main term for Q² is 1/W(D). This is the familiar Selberg-square geometry, with a direct normalization for the growing tuple.

On expanding Q into uncentered monomials write Q=∑_(d≤D)a_d∏_(p|d) I_p. Downward closure of the cutoff gives
    |a_d|≤ ∏_(p|d) (1−q_p)^−1 ≤ exp(O(k)),
in the application y=L^a,z=L² where ∑q_p=O(k). (The complementary divisor sum after taking out the displayed factors is bounded by W(D).) The CRT remainder for each product of two monomials is at most ∏_(p|[d,e])ν_p≤k^ω([d,e]). Hence the total interval error is
    ≪ exp(O(k))(∑_(d≤D) k^ω(d))² ≤ D² exp(O(k)),
where the sums are only on the selected squarefree primes and the last inequality uses
    ∑_(d≤D) k^ω(d) ≤ D∏_(z<p≤y)(1+k/p).
Thus it is unnecessary to replace all primes by y before bounding the remainder.

Take D=exp((a−2+δ) k log L) with fixed δ>0. Normalize the weights w over *all* divisors of the wheel. The resulting distribution of d independently includes each p with probability q_p, giving
    E(log d) ≤ k∑_(z<p≤y) (log p)/p = (a−2+o(1))k log L,
    Var(log d) ≤ k∑_(z<p≤y) (log p)²/p = O(k(log L)²).
Chebyshev gives W(D)=(1−O(1/k))∏_(z<p≤y)(1−q_p)^−1. Normalize by the mean *logarithmic size* rather than the maximum size of each inclusion–exclusion prime. Combining the displayed estimates bounds the number of survivors of this tuple by
    X (1+O(1/k)) ∏_(z<p≤y)(1−q_p) + O(D² exp(O(k))).

## Apply to actual cold runs

Use [Weil’s first-gap split and collision charge](https://github.com/eliottcassidy2000/math/blob/5e6264d6c2e431a4697a263da5cc6b9a4a6d5fd6/research/weil_gilbreath_near_logarithmic_cold_run_uniform_tail_20261214.md). Starts with first gap above G=exp(k/4) cost O(X/G+1) by summing disjoint first-gap intervals. For first gap at most G, fix it and the sign word. [Lagrange’s wheel-through-13 sign bound](https://github.com/eliottcassidy2000/math/blob/deae40c54336f82e2c48aaebe9594b39d7a1551f/research/gilbreath_cold_sign_wheel_integer_weights_20261214.md) gives O(Gρ^k) tuples, ρ=1.229672. Their discriminant Δ satisfies log Δ=O(k³), because every offset difference is O(kG+k²). Every lost residue is charged to a collided pair, so
    ∑_(z<p≤y) (k−ν_p)/p ≤ log Δ/(z log z)=o(k).
By Mertens, the product upper bound is exp(−(log(a/2)−o(1))k). Set a=4.06, δ=.01. Then log(a/2)>.7080, whereas log ρ+1/2<.7068. Thus summing the main terms over the short-gap tuples gives O(X exp(−k/4)). The CRT error has logarithm at most
    2(a−2+δ) k log L + O(k) = (4.14·6/25+o(1))L < L
by a fixed margin, even after summing the tuples. This proves the stated rate. Every sieving prime is less than X, so actual primes at the k labels necessarily pass the wheel.

More generally, for fixed λ>0 and k=floor(L/(C log L)) this proof gives O(X exp(−λk)) whenever
    C > 4(ρ exp(2λ)−1).
Use G=exp(λk), choose a>2ρ exp(2λ) and small δ>0 with 2(a−2+δ)<C. For λ=1/4 this endpoint is approximately 4.10955. It is a sufficient condition, not a lower bound on what other methods might achieve.

## 100-million finite check, separate from the theorem

An odd-only Eratosthenes scan through 100,000,000 sees 5,761,455 primes including 2. The maximum exact-step-two count in a run starting at an odd prime is eight (five starts achieve eight; first 55,793). The largest number of cold steps immediately followed by a mixed-mode hot jump (absolute full-gap change >2 and 2 mod 6) is seven, in sixteen maximal cold runs. These are finite calibration values, not asymptotic predictions. If the last prime available ends inside a run, only comparisons observed through the cutoff count and it is not counted as a hot append.

## Archive draws

- [Lonely Runner Bonferroni-3 checkpoint](https://github.com/eliottcassidy2000/math/commit/ce0f26477978f4d3126e42a650558d6a97207bcd): a truncation was a bookkeeping device, not the target. Here replace the truncation with a square that preserves the required zero-hit event.
- [Eight-sheet Lonely Runner comparison](https://github.com/eliottcassidy2000/math/commit/07141d4953c16e812030399dbefbe026a1f3f243): two correlated constraints must use the same lift. Here auxiliary independence prices the CRT expectation, not actual prime occurrence.
- [Decorated prime tournaments and Sylvester clocks](https://github.com/eliottcassidy2000/math/commit/6ce7838d11e510708b1ab9ed0de418fc4e281c49): separate local cancellations from a growing conductor. Here the random variable log d is exactly the conductor budget needed to turn a main term into a bound on genuine launches.

## Finite replay

```js
const n=100000000,f=new Uint8Array(n/2+1);
for(let p=3;p*p<=n;p+=2)if(!f[p>>1])for(let j=p*p;j<=n;j+=2*p)f[j>>1]=1;
let primes=1,old=0,g=0,j=0;const N=[],hot=[];
for(let p=3;p<=n;p+=2)if(!f[p>>1]){
 primes++;
 if(old&&g){
  const d=p-old-g;
  if(Math.abs(d)===2){j++;N[j]=(N[j]??0)+1;}
  else {if(j&&Math.abs(d)>2&&Math.abs(d)%6===2)hot[j]=(hot[j]??0)+1;j=0;}
 }
 if(old)g=p-old;old=p;
}
if(primes!==5761455||N.length!==9||N[8]!==5||hot.length!==8||hot[7]!==16)
 throw Error("prime census");
console.log({primes,N,hot});
```
