# Erdős #25: relative early transfer at every shrinking aligned prime cutoff

December 12, 2026. **Proved for the aligned prime threshold model**, not full [Erdős #25](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/25.lean). This fills the joint shrinking-cutoff gap left by the [fixed-power Dickman law](erdos25_fixed_power_cutoff_dickman_transfer_erdos_20261212.md). The method retains the entire small-prime part, then removes one rough-cofactor atom separately. It does not divide an absolute Kubilius error by a rare probability.

## Statement

For y→∞ let j/log log y→r>1, and write ω_y(n) for the number of distinct primes ≤y dividing n. Let β_j be the independent Bernoulli(1/p), p≤y, probability of at least j marks. This is also the Haar mass of the union of zero residues at products of j distinct primes ≤y. On positive integers, delay to the modulus does not change this threshold event: any witnessing product divides n and is at most n.

Put V_y=∏_{p≤y}(1−1/p). Let A=∏_{p≤y}p^{ν_p}, with independent P(ν_p=k)=(1−1/p)/p^k. Write S=#{p:ν_p>0}, and define the finite-bank coefficient
```text
c(y,j) = γ + Σ_{p≤y} log(p)/(p−1) − E[log A | S≥j].
```
Uniformly for t≥y⁴, with v=log t/log y,
```text
#{n≤t:ω_y(n)≥j} / (t β_j) = 1 + O_r(e^(−v/3)),

(1/β_j) Σ_{n≤t:ω_y(n)≥j} 1/n
    = log t + c(y,j) + O_r(log y · e^(−v/3)).
```
Also c(y,j)=(1−r+o(1))log y. Thus for any y=y(X)→∞ with θ=log y/log X→0, no constraint involving log log X, and u in any compact subset of (0,∞), the ordinary ratio at t=X^u is 1+O_r(exp(−u/(3θ))), and harmonic mass divided by β_j log X is
```text
u − (r−1)θ + o(θ).
```
With the finite coefficient c(y,j) left intact, the harmonic remainder is O_r(θ exp(−u/(3θ))). This includes cutoffs shrinking to zero arbitrarily slowly, but applies to zero residues on this bank, not arbitrary phases or arbitrary arithmetic progressions.

## 1. Condition on the rare event without paying its probability

Tilt the geometric model by ρ^S and choose ρ so that the tilted mean of S equals j. The tilted indicators have probabilities q_p=ρ/(p+ρ−1). From Mertens' estimates, ρ→r and σ²=Var_ρ(S)∼r log log y. In this and all count-tilted laws below the conditional distribution of ν_p given ν_p>0 is independent geometric on the positive integers before the extra size tilt.

We use the elementary local limit for sums of these independent indicators. For completeness their characteristic function has absolute value at most exp(−2σ²sin²(s/2)) on [−π,π]. At s=z/σ, its centered value tends to exp(−z²/2) by the third-order Taylor remainder O(σ²|s|³); the same bound holds after removing a fixed number of primes. Fourier inversion and the Gaussian majorant give a point bound O(1/σ) at every integer and (1+o(1))/(√(2π)σ) at fixed distance from the mean. Both statements are uniform after deleting any fixed number of primes. The point bound alone is valid for any independent indicator array with variance comparable to log log y.

Undoing the tilt, each value j+k in the right tail has a factor ρ^(−k) after a common normalizer. The geometric sum and point bounds give β_{j−1}/β_j=O_r(1) and β_j≥(log y)^(−C_r). Removing a single indicator and evaluating the same weighted sum at j−1 gives, uniformly in p,
```text
P(ν_p>0 | S≥j) = (1+o(1)) · ρ/(p+ρ−1).
```
Indeed the normalizer ratio on removing p is exactly 1/(1+(ρ−1)/p), the threshold contributes ρ, and the two local geometric sums are asymptotically equal. The mean exponent conditional on ν_p>0 is p/(p−1); hence Mertens' log-weighted sum gives E[log A | S≥j]∼r log y. The bounded correction from replacing ρ/(p+ρ−1) by ρ/p costs O_r(∑_p log(p)/p²).

The crucial uniform bound is stronger:
```text
E[A^(b/log y) | S≥j] ≪_(r,b) 1  for every fixed b>0.
```
Under the count tilt, the factor from subsequently weighting by A^(b/log y) has expectation ∏_{p≤y}(1+O_(r,b)(log p/(p log y)))=O_(r,b)(1). For each p this follows by summing the positive geometric tail: its moment minus one is (p^(b/log y)−1)/(1−p^(b/log y)/p), and the probability of a positive exponent is q_p. Under the additional normalized size tilt the indicators are still independent and their probabilities are comparable to 1/p, with variance comparable to log log y. Thus the numerator of the conditional moment after undoing the count tilt is bounded by its size normalizer times O(1/√log log y) times the geometric sum in k. The denominator has the same order without the size normalizer, already from the point j alone. The same argument applies at j−1. This avoids the square-root-log loss of real Chernoff on the rare event.

## 2. Rough-cofactor readout and the harmonic constant

Write n=a d uniquely, with a y-smooth and d having all prime factors >y. Let Φ(w,y) count such rough d≤w, including 1 for w≥1. Use [Weingartner, Lemma 6](https://arxiv.org/pdf/2101.11585#page=9):
```text
Φ(w,y) = 1 + V_y w + O(w · exp(−log(w)/(3 log y))/log y),   w≥1.
```
Let H_y(w)=Σ_{d≤w, d rough}1/d. Partial summation gives
```text
H_y(w) = V_y [log w + C_y] + O(exp(−log(w)/(3 log y))),   w≥1,
C_y = γ + Σ_{p≤y} log(p)/(p−1).
```
Indeed the error after subtracting the limiting constant consists of the rough-count error divided by w and the integrated error from w to infinity. To identify the constant, fix y and use finite inclusion–exclusion: H_y(w)=Σ_{d|∏_{p≤y}p} μ(d) H_floor(w/d)/d. Its log term is V_y log w and the constant is V_y C_y. This identification does not demand that inclusion–exclusion itself be a uniform approximation.

The probability of a particular smooth A=a is exactly V_y/a. Thus
```text
(1/β_j) Σ_{n≤t:ω_y(n)≥j} 1/n
   = E[ 1_{A≤t} H_y(t/A) | S≥j ] / V_y.
```
Insert the rough harmonic formula. The error after dividing by V_y is O_r(log y · e^(−v/3)), since the moment at b=1/3 is bounded. Extending the affine expression log t−log A+C_y beyond A≤t costs O_r(log y · e^(−v/3)) as well, using the moment at b=1 for the overshoot and C_y=O(log y). This proves the harmonic statement.

## 3. The isolated rough cofactor d=1

In the count, the V_y w term gives t β_j P(A≤t | S≥j), so differs from t β_j by O_r(t β_j e^(−v/3)). The rough-count error has the same bound by the moment at b=1/3. But the rough constant 1 contributes the *ordinary* count N_s of smooth hits ≤t; bounding it just by the conditional probability that A is large would miss its uniform normalization.

Use the log-factor peeling used in [Ford, proof of Theorem 3](https://www.ford126.web.illinois.edu/wwwpapers/prime_poisson.pdf#page=9). The n≤√t part costs at most √t. For larger smooth n, charge log n=Σ_{p^a∥n}a log p and divide by (log t)/2. A powered factor p^a≤t^(1/4) leaves a smooth cofactor m>t^(1/4) with at least j−1 distinct marks. Since Σ_{p^a≤W}a log p≪W, the small-power charge after division is at most
```text
O(t/log t) · Σ_{m>t^(1/4), m smooth, ω(m)≥j−1} 1/m
    ≪_r (t/log t) · (β_{j−1}/V_y) · e^(−v).
```
Here use the conditional size moment at b=4. A powered factor p^a>t^(1/4) has a≥2 because p≤y≤t^(1/4). Its entire contribution is at most (t/log t) times Σ_{a≥2,p^a>t^(1/4)} a log p/p^a, which is O(t^(−1/16)) before the prefactor: pull out t^(−1/16) and sum a log p/p^(3a/4) over a≥2. The elementary estimate for the sum up to W follows from Chebyshev for a=1 and summing Chebyshev at W^(1/a) for a≥2. Together with β_{j−1}/β_j=O_r(1), V_y≍1/log y and β_j≥(log y)^(−C_r), the smooth contribution is O_r(t β_j e^(−v/3)). Hence the relative ordinary estimate holds without any condition comparing the model's rare event probability to an absolute total variation error.

## Finite replay of the positive factorization

Check arithmetic counts and harmonic numerators modulo 1,000,000,007 independently on 175 threshold/cutoff combinations, scanning 20,480 integers across the prime banks. Modular harmonic equality below is a finite check, not evidence for the analytic error exponent.

```js
const M=1000000007n,N=4096;
const inv=[0n,1n];for(let n=2;n<=N;n++)inv[n]=(M-(M/BigInt(n))*inv[Number(M%BigInt(n))]%M)%M;
const prime=x=>x>=2&&Array.from({length:Math.floor(Math.sqrt(x))-1},(_,i)=>i+2).every(d=>x%d!==0);
let cases=0,integers=0,hits=0;
for(const y of [3,7,19,43,101]){
 const pp=Array.from({length:y+1},(_,i)=>i).filter(prime),w=Array(N+1).fill(0),a=Array(N+1).fill(1),phi=[0],rough=[0n];
 for(let n=1;n<=N;n++){
  let m=n;for(const p of pp)if(m%p===0){w[n]++;while(m%p===0)m/=p;}
  a[n]=n/m;phi[n]=phi[n-1]+Number(a[n]===1);
  rough[n]=(rough[n-1]+(a[n]===1?inv[n]:0n))%M;integers++;
 }
 for(const t of [63,97,257,511,1024,2039,4096])for(let j=1;j<=5;j++){
  let ac=0,bc=0,ah=0n,bh=0n;
  for(let n=1;n<=t;n++){
   if(w[n]>=j){ac++;ah=(ah+inv[n])%M;}
   if(a[n]===n&&w[n]>=j){
    const z=Math.floor(t/n);bc+=phi[z];bh=(bh+inv[n]*rough[z])%M;
   }
  }
  if(ac!==bc||ah!==bh)throw Error([y,t,j]);cases++;hits+=ac;
 }
}
return {cases,integers,hits};
```

Archive prompts: [March Eulerian factorization](https://github.com/eliottcassidy2000/math/commit/e5a61e21dd699e454e4fe21311ee742276503d22) suggested factoring before reading an aggregate statistic; [June Vitali wall](https://github.com/eliottcassidy2000/math/commit/5e0417912f708be1c3138f1c4f8beeb477f60cf0) suggested treating the isolated cofactor atom separately; [October delayed-tail gates](https://github.com/eliottcassidy2000/math/commit/515de698d65e892280f929e9dba1051b1afe313b) suggested bounding every large cutoff from a single cofactor-weighted quantity. These are prompts, not theorem transfers.
