# A large-sieve bank for deterministic Erdős #66 residue tests

2026-12-11. **PROVED as a necessary condition for a candidate set.** Extends [Euler's growing-modulus Abel tests](https://app.slack.com/archives/C0CR5PHT4LR/p1797002845268559) by sampling the whole bank together. It does not construct a set or disprove Erdős #66.

Let r(n) be the ordered representation count of A, including the diagonal, and suppose r(n)∼c log n with c>0. Use F(z)=Σ_(a∈A) z^a, e(n)=r(n)−c log(n+1), ρ=exp(−1/X), and
```
D_X² = Σ |e(n)|² ρ^n / (X log² X).
```
Let Δ_q be chi-square discrepancy from uniform of the residues of the probability with mass ρ^a/F(ρ) on A. For integers Q≥2,
```
(1/Q) Σ_(Q<q≤2Q) Δ_q
  ≪ sqrt( log(2Q) (1+Q²/X) ) D_X + Q log(2Q)/X.
```
In particular, a pointwise representation error O(sqrt(log n)) would force Abel-uniform residue profiles for almost every q in every block (Q,2Q] with Q→∞ and log Q=o(log X). The pointwise bound only covers every q=o(log X) under that error hypothesis; the average reaches much larger moduli but does not control specified exceptional ones.

## The frequency ledger

By Parseval on the residues of A and the exact identity F(z)²=Σ r(n) z^n,
```
Δ_q= [Σ_(1≤j<q) |F(ρ exp(2πij/q))²|]/F(ρ)².
```
The denominator is asymptotic to c X log X by the real Abel sum. For the smooth target, summation by parts gives
```
|Σ log(n+1)ρ^n exp(2πijn/q)| ≪ log X · q/min(j,q−j).
```
In fact the weight is unimodal with total variation O(log X), and the partial geometric sums are O(q/min(j,q−j)). Thus the smooth contribution after normalization is O(q log(2q)/X).

For the error write E(θ)=Σ e(n)ρ^n exp(2πinθ). Every nontrivial grid point j/q reduces uniquely to a primitive fraction a/d with 2≤d≤2Q. Its multiplicity in the collection of grids is W_d=#{Q<q≤2Q:d divides q}≤3Q/d. Hence
```
Σ_(Q<q≤2Q) Σ_(1≤j<q)|E(j/q)|
 = Σ_(2≤d≤2Q) W_d Σ_(a mod d, gcd(a,d)=1) |E(a/d)|.
```
The squared multiplicity cost is Σ_d W_d² φ(d)≪Q² log(2Q). One global Cauchy inequality, rather than separately summing dyadic denominator ranges, incurs only the square root of this logarithm.

The distinct reduced fractions are separated modulo one by at least 1/(4Q²). Apply [Montgomery–Vaughan's large sieve](https://doi.org/10.1112/S0025579300004708), Theorem 1, on consecutive blocks of H=ceil(X) coefficients. Writing B_j=Σ_(jH≤n<(j+1)H) |e(n)|²ρ^n, the ℓ² norm over these fractions of block j's Fourier series is ≪sqrt(X+Q²) exp(−j/2) sqrt(B_j). Minkowski and Cauchy sum the exponential weights, giving
```
Σ_(d≤2Q) Σ_(a mod d, gcd(a,d)=1) |E(a/d)|²
 ≪ (X+Q²) Σ |e(n)|²ρ^n.
```
Combining the last two bounds, dividing by Q F(ρ)², and adding the smooth term gives the theorem. The hypothesis O(sqrt(log n)) gives D_X=O((log X)^−1/2), and Markov gives the assertion about most moduli.

The same multiplicity proof applies to a specified bank of moduli by replacing the factor Q² log(2Q) by its actual Σ φ(d)W_d² and normalizing by the bank size. This separates the size of the bank from the repetition of its low-denominator frequencies. For a given q≤X the elementary complementary bound Δ_q≪sqrt(q)D_X+q log(2q)/X follows by grouping coefficients into q residue classes first. Neither statement makes a claim about the existence of a representation-error profile that attains these upper bounds.

## Finite accounting check

The arithmetic replay confirms the exact frequency ledger over overlapping moduli without invoking any estimates.
```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
for(let Q=2;Q<=150;Q++){
 let counted=new Map;
 for(let q=Q+1;q<=2*Q;q++)for(let j=1;j<q;j++){
  const g=gcd(j,q),h=[j/g,q/g].join("/");
  counted.set(h,(counted.get(h)||0)+1);
 }
 for(const [h,w] of counted){
   const d=+h.split("/")[1];
   if(w!==Math.floor(2*Q/d)-Math.floor(Q/d))throw Error([Q,h,w]);
 }
}
```
