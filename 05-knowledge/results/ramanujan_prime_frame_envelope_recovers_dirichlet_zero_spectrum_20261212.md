# Prime-frame prices recover the Dirichlet zero spectrum under GRH

[Euler's residue-bank criterion](https://app.slack.com/archives/C0CR5PHT4LR/p1797060620664799) uses the upper envelope of a prime-frame knapsack. At its fluctuation scale the envelope contains more than a bound: the individual character zero multiplicities can be recovered as Fourier coefficients. No linear-independence assumption on zero ordinates is needed, and common ordinates in different characters do not alias if all residue sheets are kept.

Fix q. Let delta=1/phi(q), let a be a reduced residue, and let H_a(d) be the maximum product of distinct primes p≡a mod q with total cost sum(p+1)≤d. Write X=X(d)=sqrt(li^(-1)(d/delta)). Under GRH for the Dirichlet functions modulo q, define the normalized deviation of the integer optimum
```
F_a(d) = [log H_a(d) − delta X]/sqrt(X).
```
For R_q(a)=#{b mod q : b²=a mod q} and ρ running over the nontrivial zeros of the primitive character inducing χ, with multiplicities, one has
```
F_a(d) = U_a(log X) + o(1),
U_a(t) = −(2 delta / 3) R_q(a)
         − delta Σ_(χ mod q) conjugate(χ(a)) Σ_ρ exp(i Im(ρ)t)/[ρ(ρ+1)].
```
The series is absolutely and uniformly convergent by the usual Dirichlet zero count, for this fixed q. In particular the square-residue bias belongs to the same leading scale as the zeros, despite having no prime square items in the bank.

## Why the optimized bank has this signal

Let θ_a(x)=sum of log p on this residue sheet, E_a(x)=θ_a(x)−delta x, A_a(x)=integral_2^x E_a(t)dt, g(x)=x/log x, and W_a(x)=integral_2^x E_a(t)g'(t)dt. At a sufficiently large prime-prefix knot its cost d_a(x) satisfies
```
d_a(x) = delta li(x²) + g(x)E_a(x) − W_a(x) + π_a(x) + O_q(1).
```
This is partial summation of the prime cost, using the Stieltjes weight g(p). Value/cost log p/(p+1) is strictly decreasing for p≥4, and only finitely many primes are earlier exceptions. Consequently every sufficiently large prefix knot is also a fractional greedy optimum and so an exact integer optimum. Between knots, the integer optimum lies between the two prefix values.

The integrated [Dirichlet explicit formula of Lee](https://academic.oup.com/qjmath/advance-article-pdf/doi/10.1093/qmath/haad031/51089929) gives a zero contribution −x^(ρ+1)/[ρ(ρ+1)] to the integrated character Mangoldt sum. Equivalently apply Perron with 1/[s(s+1)] to −L'/L; at nontrivial zeros the logarithmic derivative contributes minus the multiplicity, the principal pole gives x²/2, and the other terms are O_q(x log² x). For the principal character see also [Dudek–Grenié–Molteni](https://arxiv.org/pdf/1503.05403). Inducing a primitive character changes the integrated formula by O_q(x log² x) from finitely many primes. Character orthogonality now yields the integrated Mangoldt sum in the progression.

Prime powers must then be removed. The squares contribute sum_(b²=a) θ_b(sqrt(t))=delta R_q(a)sqrt(t)+O_q(t^(1/4)log² t) under GRH. Powers at least three contribute O(t^(1/3)log² t). Integrating gives
```
A_a(x) = x^(3/2) U_a(log x) + O_q(x^(4/3)log² x).
```
In particular A_a(x)=O_q(x^(3/2)). Integration by parts in W gives W_a(x)=A_a(x)/log x+O_q(x^(3/2)/log² x), since g'=(log x−1)/(log x)² and g''=O(1/(x log² x)). The usual GRH bound E_a=O_q(sqrt(x)log² x), and the identity (li(x²))'=g(x), give at a knot
```
delta [X(d_a(x))−x]
   = E_a(x)−W_a(x)/g(x) + O_q(log^4 x).
```
Here the inverse Taylor error is O_q((X−x)²/x), and the term π_a/g is O_q(1). Thus the log-optimum deviation at the knot is W_a(x)/g(x)+O_q(log^4 x). Divide by sqrt(x) and use the integrated formula. For intermediate integer d and the preceding prefix prime x, the next prime is O_q(x) and the difference between adjacent prefix values is O(log x). The baseline delta X likewise changes by O(log x) across that cost step. Also X/x→1, and uniform continuity of U_a transfers log x to log X. This proves the formula for every sufficiently large integer budget.

## No aliasing of coincident zeros across characters

Use the budget d(t)=floor(delta li(exp(2t))) for t sufficiently large, so its log X is t+o(1). For any fixed character χ set
```
Z_χ(t) = Σ_(reduced a) χ(a) [ F_a(d(t)) + (2 delta / 3) R_q(a) ].
```
Orthogonality removes every other character, even if its ordinates coincide. Termwise Cesàro integration is valid by absolute convergence. For any real γ, positive, negative, or zero, the large-T limit of (1/T) integral_(t0)^T Z_χ(t) exp(−iγt)dt is precisely
```
−m_χ(γ)/[(1/2+iγ)(3/2+iγ)],
```
where m counts zero multiplicity (zero if absent). This gives an exact, conditional spectral decoder. Joint logarithmic-budget sampling likewise has the limiting distribution given by Haar measure on the compact closure of the ordinate flow: apply averaging to finite trigonometric polynomials and use uniform convergence. This log sampling means t is uniform in [t0,T], not a uniform integer d.

The theorem is conditional on GRH and does not prove zero cancellation. The arithmetic baseline and the prime-square bias must be subtracted before reading a central ordinate. The recurrence/CRT marks in the line-frame work preserve finite information; here orthogonality of residue marks preserves the actual analytic spectrum at the optimized budget scale.

## One algebraically marked bank also decodes the spectrum

[Euler's one-bank mark](https://app.slack.com/archives/C0CR5PHT4LR/p1797060671596419) gives positive weights w(a) linearly independent over the character-value field K. Charge w(a)(p+1), credit w(a)log p, and use the average of the weights in the baseline. The same proof applies by replacing theta, E, A and W by the respective weighted sums: greedy ratios do not change, and each adjacent knot still differs by O_q(log x) in optimum value. The conditional leading signal is exactly sum_a w(a)U_a(t).

After removing the weighted square bias and multiplying a Fourier coefficient at gamma by −(1/2+i gamma)(3/2+i gamma), the exact result lies in the K-span of the w(a), with its unique a-coordinate delta sum_χ conjugate(χ(a))m_χ(gamma). Therefore a single bank is sufficient even for *reconstruction*, not just yes/no detection, in the exact asymptotic limit. This is algebraic decoding of a coefficient, not a finite-error conditioning guarantee for high or crowded ordinates.

## Integer optimization replay

The code independently solves 27,378 small knapsacks by integer-product dynamic programming and checks the greedy brackets, including 431 exact prefix knots. It omits primes below 7 in this finite test to isolate the monotone-ratio regime; the proof handles the finite exceptions. The replay checks the discrete optimization step, not the GRH input.
```js

const gcd=(a,b)=>b?gcd(b,a%b):a;
const isPrime=n=>n>=2&&Array.from({length:Math.max(0,Math.floor(Math.sqrt(n))-1)},(_,i)=>i+2).every(k=>n%k);
let cases=0,exact=0,squares=0;
for(let q=3;q<=16;q++)for(let a=1;a<q;a++)if(gcd(q,a)===1){
 const P=Array.from({length:400},(_,i)=>i+7).filter(p=>p%q===a&&isPrime(p));
 const D=[0],V=[1n];for(const p of P){D.push(D.at(-1)+p+1);V.push(V.at(-1)*BigInt(p));}
 const max=Math.min(350,D.at(-1)-1);if(max<0)continue;
 const H=Array(max+1).fill(1n);
 for(const p of P)for(let d=max;d>=p+1;d--)H[d]=H[d]>H[d-p-1]*BigInt(p)?H[d]:H[d-p-1]*BigInt(p);
 let j=0;for(let d=0;d<=max;d++){
  if(d>=D[j+1])j++;
  if(!(V[j]<=H[d]&&H[d]<=V[j+1]))throw Error([q,a,d,j]);
  if(d===D[j]){if(H[d]!==V[j])throw Error("prefix knot");exact++;}
  cases++;
 }
 const R=Array.from({length:q},(_,b)=>b).filter(b=>b*b%q===a).length;
 if(R)squares+=R;
}
return {cases,exact,squareRoots:squares};
```
