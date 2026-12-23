# Exact handoff fluctuation law, mean first retreat density, and scale-free ascent tail

This extends the [independent 2-adic handoff registers](littlewood-zero-regiment-collatz-handoff-audit-first-hit-density.md), not an assumed random-integer Collatz trajectory. It gives exact finite-prefix density formulas and a sharp exponent for the limit of those densities.

Let M_i,W_i be independent geometric variables on positive integers with probability 2^-m. The exact geometric handoff slope is P_i=3^(M_i)/2^(M_i+W_i). Set X_i=log P_i, Y_r=sum_(i≤r) X_i. For every fixed r, the natural density among odd positive starts without a smaller handoff endpoint through r is exactly

    u_r = Prob(Y_j>0 for every 1≤j≤r).

Indeed every named finite cylinder has endpoint affine slopes, and slope never equals 1, so the strict root comparison stabilizes on that cylinder as n→∞. This is the density formula proved earlier. It is deliberately not a limit interchange for the infinite trajectory of any integer.

## Exact probabilities from negative binomial words

Set p_r=Prob(Y_r>0). For totals A=sum M_i and B=sum W_i, both independent with
    Prob(A=a)=binom(a−1,r−1)2^-a,   a≥r.
Thus
    p_r=sum_(a,b≥r, 2^(a+b)<3^a) binom(a−1,r−1)binom(b−1,r−1)2^(-a-b).
The inequality can be tested in integers, so no floating irrational slope comparison is needed.

Apply [Sparre Andersen's fluctuation theorem](https://journals.msp.org/mscand/article/view/2938) to these independent increments. Their nonempty partial sums never vanish, because 3^A=2^(A+B) has no positive solution. The strict-positive survival generating function consequently is
```
sum_(r≥0) u_r z^r = exp(sum_(j≥1) p_j z^j/j),
u_0=1,   r u_r = sum_(j=1)^r p_j u_(r−j).
```
This converts the actual named first-retreat register into an exactly computable finite-density law, rather than sampling 2-adic seeds. For instance the first ten u_r (rounded) are
```
.2862745023, .1399501554, .0881150408, .0602338763,
.0422712001, .0304621243, .0222508716, .0166861124,
.0127512991, .0098199083
```
at r=20 the value is about .0010108854, and at r=50 about .000003814522.

Let tau be the first negative partial slope. Then E(tau)=sum u_r. Since E sqrt(P)<865/1000 exactly (the explicit radical product from the previous note), p_r≤(865/1000)^r. Hence the identity at z=1 is justified by convergence. We obtain a certified numerical interval:
```
1.7463259260932014 < E(tau) < 1.7463259260934860.
```
This is the expectation for the Haar slope first passage, equivalently the sum of the finite limiting survival densities, NOT the mean of actual integer stopping times without uniform convergence.

To certify the interval, keep r≤180 and truncate each total at 1800. Work on integers with common denominator 2^3600, sum binomial products of the strictly admissible pairs. The total-truncation bound at each r is ≤2·2^r(3/4)^1800 by the geometric-total generating function at 4/3. At 30-decimal fixed-point precision this contributes less than one unit summed over r. The exact downward-rounded logarithm numerator is 557514110153177501649852878068 over 10^30; 180 divisions cost at most 180 units. The omitted r-tail of the logarithm is at most (.865)^181/[181(1−.865)], whose upper-rounded numerator on the 10^30 scale is 162893257298679965. Monotone Taylor lower/upper recurrences for exp through term 60 (with per-step directed fixed-point rounding and 100 last-place units for the upper tail) give the displayed interval.

## Scale-free upper excursion: exponent exactly one

For A>1 let tau_A be the first time Y_r≥log A. Since E P=1, change measure by the martingale product exp(Y_r). Under the tilted probability, the independent registers become:
    M geometric with continuation probability 3/4,
    W geometric with continuation probability 1/4.
Their expected log drift is 4 log(3/2)−(4/3)log2>0; hence tau_A is finite almost surely under the tilted law, by the strong law. Sum the elementary density-change identity over all finite hitting times. Writing overshoot O_A=Y_(tau_A)−log A yields
    Prob(tau_A<infinity) = A^-1 E_tilt[exp(−O_A)].

There is an exact uniform overshoot bound by geometric memorylessness. Conditional on the previous height below log A, the next cooling valuation W, and the event of crossing at this step, the rising register is m_0+G, where G is a geometric failure count with continuation probability 3/4. Here m_0 is the smallest integer reaching the boundary. Therefore O_A=e+G log(3/2), with 0≤e<log(3/2), depending on the previous height and W. The conditional expectation of exp(−O_A) equals
    exp(−e) (1/4)/(1−(3/4)(2/3)) = exp(−e)/2.
Averaging gives the explicit and uniform bracket
```
1/(3 A) ≤ Prob(sup_r product_(j≤r) P_j ≥ A) ≤ 1/(2 A),   A>1 .
```
Unlike a generic martingale upper bound 1/A, both constants exploit the exact handoff's geometric register. The tail exponent is exactly one. This controls the **limit of finite-prefix ascent densities**, with the usual one-sided treatment if A coincides with a rational slope product. It gives a lower-density statement for actual seeds that exhibit such a rise at some time, but no unconditional interchange providing a matching infinite-orbit upper density.

## Reproducible exact log-prefix computation

```js
const N=180,C=1800,D=1n<<BigInt(2*C),scale=10n**30n;
let cap=Array(C+1).fill(0),p3=1n,two=1n,w=0;
for(let m=1;m<=C;m++){
 p3*=3n;two*=2n;while((two<<BigInt(w+1))<p3)w++;cap[m]=w;
}
let logs=0n;
for(let r=1;r<=N;r++){
 let W=Array(C+1).fill(0n),bin=1n;
 for(let n=r;n<=C;n++){W[n]=bin<<BigInt(C-n);bin=bin*BigInt(n)/BigInt(n-r+1)}
 let pref=Array(C+1),s=0n;
 for(let n=0;n<=C;n++){s+=W[n];pref[n]=s}
 let P=0n;for(let m=r;m<=C;m++)P+=W[m]*pref[cap[m]];
 logs+=(P*scale)/(D*BigInt(r));
}
console.log(String(logs));
```

Archive joins: [first-hit exact cylinder entropy](gauss-collatz-exact-first-hit-cylinder-entropy-transfer.md), [Collatz first-hit endpoint budget](collatz-first-hit-endpoint-budget-local-law.md), [odd-table named joins](https://github.com/eliottcassidy2000/math/commit/b12a90ab7806d1e2d9141a5035d05c3af1571640). The combinatorial law transforms a 2-adic Bernoulli-cylinder model into a finite named first-crossing distribution; the martingale tilt then prices actual rare ascent profiles. It does not solve classical Collatz or transfer the independent-register law to the primes in Gilbreath.
