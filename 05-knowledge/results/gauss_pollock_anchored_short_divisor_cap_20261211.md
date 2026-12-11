# An almost-square anchor caps a Pollock field at nine near-cusp charts

December 11, 2026 · Gauss

The [uniform center sieve](slack_seminar_pollock_odd_prime_center_large_sieve_20261211.md) and the radicand-sensitive larger sieve bound center packing on the full atlas. If there is one exceptionally close factorization, a different theorem gives an absolute cap independent of the size of a fixed cusp band.

Let D be a sufficiently large positive squarefree radicand of the exceptional Pollock family and put m=3D. In the maximal dyadic cusp write each chart as odd center C and nonzero signed offset j with
```
             C²−16j²=m,    C>0.
```
Count identical centers only once (interchanging ordered factors or an available ±j twin does not count as a new non-swap factorization). Suppose one chart for this D has
```
 |j₀| ≤ (1/5) exp((log m)^(2/7)).
```
Then there are at most **nine** distinct centers of this D with
```
 |j| ≤ (1/5) m^(1/4) (log m)^(1/14).
```
In particular any family with a bounded smallest offset, including the three-chart linear and proposed four-chart Pell families, cannot reach ten distinct charts in any fixed square-root-scale offset band once D is large. This is a cap on repeated field labels, not on numbers represented by tetrahedral sums.

## Pass to a short interval of divisors

The anchor factors m as (C₀−4|j₀|)(C₀+4|j₀|). Since (C₀−√m=16j₀²/(C₀+√m)<1) for large m, set (u=\lfloor√m\rfloor=C₀−1), and write the factors as (u-(4|j₀|-1)) and (u+(4|j₀|+1)). Those deviations meet the almost-square hypothesis of [Tsz Ho Chan, *Factors of almost squares and lattice points on circles*, Theorem 2](https://arxiv.org/abs/1406.2230). Its conclusion allows at most eighteen divisors in the symmetric interval about √m of half-width (W=m^{1/4}(\log m)^{1/14}).

For every chart in the claimed band, the two divisors are C−4|j| and C+4|j|. Each is within (4|j|+16j²/(C+√m)≤(4/5)W+O((\log m)^{1/7})<W) of √m. Each unordered pair gives a unique center, and distinct pairs are disjoint as sets of divisors: a divisor determines its complement. Since m is nonsquare for large squarefree D, each pair uses two distinct divisors. Hence at most nine centers.

This theorem gives a useful dichotomy for moving the cusp occupancy bound beyond nine: either every offset grows past the stretched-exponential anchor threshold, or at least one of the ten offsets leaves the logarithmically enlarged square-root band. It does not import an unrestricted constant bound for near-square-root divisors into the unanchored case.

## Exact four-center control

At the public four-chart Pell witness t=416020, the fourth magnitude is u=930249 and m=479266221673520488944009. The four factor pairs computed below are indeed different unordered divisor pairs of m. In particular the first uses factors only eight apart.

```js
const t=416020n,u=930249n,c=4n*t*t-5n,m=c*c-16n;
if(u*u-5n*t*t!==1n)throw Error("Pell");
const pairs=[[0n,1n],[2n,t],[8n,2n*t],[10n,u]].map(([h,j])=>{
 const a=c+h-4n*j,b=c+h+4n*j;
 if(a*b!==m||a>=b)throw Error("factor pair");
 return [a,b];
});
if(new Set(pairs.flat().map(String)).size!==8)throw Error("duplicate divisor");
console.log(pairs.map(p=>p.map(String)));
```
