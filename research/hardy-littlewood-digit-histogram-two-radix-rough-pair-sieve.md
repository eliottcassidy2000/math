# Two power-sized carry marks survive a fixed-power rough-pair sieve

The [average-modulus histogram theorem](https://github.com/eliottcassidy2000/math/blob/a7bbf47742296f2d4b162e3df19dc5c9159fc578/research/hardy-littlewood-fixed-digit-histogram-near-linear-log-crt-range.md) evaluates the integer carrier of the two-mark triangle. The same error budget survives **simultaneously sieving both candidate primes through a fixed power**. The sieve still does not distinguish primes from all survivors.

Use a binary upper word of k bits with a fixed count w=k/2+O(√(k log k)), and any fixed suffix forcing n≡3 mod 8. Expectations are uniform over exactly that upper histogram. Use first-depth marks u|n+1 and v|n+3 at distinct primes
```
u,v > exp(√k),       uv ≤ exp(γk).
```
For any fixed tolerance η>0 there are fixed positive γ,α with z=exp(αk), such that
```
Σ_(u,v) (log u)(log v) Pr[u|n+1, v|n+3, no odd prime ≤z divides n(n+2)]
  = (1+O(η)+o(1)) · V(z) · (γ²/2)k²,
V(z)=∏_(3≤q≤z, q prime)(1−2/q).
```
The absolute constant in O(η) may be chosen uniformly by tuning α; the o(1) is for k→∞ with the chosen parameters fixed. In particular the same marked sum with actual twin indicators is at most the right-hand upper bound. It has the right order on this integer carrier after sieving, since V(z) is of order (log z)⁻². This does not assert the true prime main term, any lower bound on actual twins, or an evaluation of the entire prime-weighted middle band.

## The averaged CRT error survives divisor weights

Let E(m) be the relative-error majorant from the Farey-shell theorem, so Σ_(m≤Q, m odd) E(m) ≪ Q exp(−c√k) for Q≤exp(c_0 k). For our histogram, the unconditional binary probability of its fiber is ≥k^(−C). Thus the conditional mass of a single residue mod m is at most k^C(1/m+2^(-k)); in the same modulus range (shrink c_0 below log 2), its relative error is also bounded by a polynomial. Use E_*(m)=min(E(m),C'k^(C')). In each dyadic shell R/2<m≤R,
```
Σ E_*(m)² ≪ k^(C') R exp(−c√k).
```
A selected squarefree sieve divisor d is coprime to uv, and m=uvd. Its forbidden conditions describe exactly 2^ω(d) CRT roots together with the two marks. The number of representations of any such m by ordered u,v is at most ω(m)², since d is determined once the two primes are chosen. After including the two log weights and any polynomially bounded coefficients of sieve divisors, the total CRT error is therefore bounded by a polynomial in k times
```
Σ_(m≤exp(c_0 k), m odd) 2^ω(m) E_*(m)/m.
```
This is stretched-exponentially small. In fact 4^ω(m)≤τ_4(m), where τ_4 counts ordered factorizations into four positive factors, and Σ_(m≤R) τ_4(m)≤R(1+log R)³ by summing over the first three factors. Apply Cauchy–Schwarz within each dyadic shell, and then sum the O(k) shells. The use of the capped error is important: a sparse exceptional set of moduli alone does not bound their weighted multiple-divisor contribution.

## Finite-power sieve via geometrically shrinking prime blocks

The product of the blockwise upper truncations is the classical Hooley variation of Brun’s sieve (see [Ford’s notes](https://ford126.web.illinois.edu/sieve2023.pdf#page=16)). The argument here uses both side bounds and budgets their combined moduli after conditioning on the digit histogram.

Delete u and v from the sieve primes: each marked root automatically avoids both forbidden residues at its radix, since u,v>3. Partition the remaining odd primes into blocks
```
z^(2^(-i-1)) < q ≤ z^(2^(-i)),   i=0,1,…,
```
ending when the lower limit drops below 3. For a fixed n let U_i be the even Bonferroni truncation through R_i=R+2i events in block i (R even), and L_i the truncation through R_i−1. If A_i is the indicator of no forbidden root in that block, then U_i≥A_i≥L_i and U_i≥0. Hence
```
Π U_i − Σ_i (U_i−L_i) Π_(j≠i) U_j  ≤  Π A_i  ≤  Π U_i.
```
Indeed the difference between the upper product and the true product telescopes, replacing factors one at a time; each difference term is bounded by the corresponding term on the left. Every divisor used in either bound is at most
```
exp( (2R+4) log z ),
```
since Σ 2^(-i)(R+2i)=2R+4. Its coefficient has absolute value at most 1 plus the number of blocks, which is O(log k). Choose γ+(2R+4)α<c_0. All the combined moduli are then in the proven error range, so we can evaluate these upper and lower expressions in the independent CRT local model, with a total stretched-exponential error.

In that model the forbidden-root event at q has probability 2/q. The sum of those probabilities in each block is bounded by an absolute constant Λ, by Chebyshev's bound and partial summation, since consecutive endpoints have logarithms in ratio 2. The survival probability v_i in each block is bounded below by an absolute positive constant (use q≥3 and the same bound). The normalized error between E U_i and v_i, and the normalized gap E(U_i−L_i)/v_i, are at most C Λ^(R_i)/R_i!: the Bonferroni gap is the R_i-th elementary symmetric sum of the event probabilities. For fixed sufficiently large R the sum of these relative errors over all blocks is <η, uniformly in the number of blocks. Thus the two sieve products bracket the CRT product with relative error O(η).

The CRT product for a marked pair is (uv)^(-1) times the product with u and v removed. Removing them changes V(z) by 1+O(exp(−√k)). Finally the sum of (log u/u)(log v/v) on the specified log triangle is (γ²/2)k²+O(k^(3/2)), as in the unsieved theorem. This proves the bounds.

The operation separates the digit constraint from the sieve's local radius: the [span-150 minimal wheel certificate](https://github.com/eliottcassidy2000/math/blob/a92fe4022299886fd8d9e7ea316701df74ba4e28/research/gilbreath-span150-minimal-wheel-certificates.md) is a different exact example where keeping the relevant joint condition is cheaper than treating all observations as interchangeable. Here the cumulative product of the sieve divisors, not just the number of prime tests, is what has to stay inside the CRT budget.

## Finite check of the product inequality

The 110,592 cases below check all hit masks on three four-event blocks at even truncations 0,2,4. The asymptotic error bound above does not rely on this finite check.

~~~js
let tests=0;const pop=x=>{let n=0;while(x){x&=x-1;n++;}return n;};
const up=(n,r)=>{let x=0,c=1;for(let j=0;j<=Math.min(n,r);j++){x+=(j%2?-c:c);c=c*(n-j)/(j+1);}return x;};
for(const a of [0,2,4])for(const b of [0,2,4])for(const c of [0,2,4]){
 const R=[a,b,c];for(let m=0;m<4096;m++){const A=R.map((r,i)=>pop((m>>(4*i))&15)),U=A.map((u,i)=>up(u,R[i])),L=A.map((u,i)=>up(u,R[i]-1));const hi=U.reduce((p,x)=>p*x,1);const lo=hi-U.reduce((s,u,i)=>s+(u-L[i])*U.reduce((p,v,j)=>p*(j===i?1:v),1),0);
 if(lo>+(m===0)||hi<+(m===0))throw Error([R,m,lo,hi]);tests++;}
}
if(tests!==110592)throw Error(tests);
~~~
