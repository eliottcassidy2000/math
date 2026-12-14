# Two retained divisors give a fourth-power log-log saving in the Erdős–Straus near-quarter window

Extend [Hardy's one-square-divisor cubic-log sieve](https://github.com/eliottcassidy2000/abstract-structures/commit/af2235eee01e5fbf07ce89a79aca7661a6dbf23c), which gives a way to count many legal auxiliary-prime classes within one row. Retaining a reduced fraction of **two** available divisors gives the next power.

**Theorem.** Fix A>0. For some c_A>0, all but O_A(X exp(−c_A(log log X)^4)) primes p in [X,2X] admit an Erdős–Straus decomposition whose smallest denominator x has 0<4x−p≤(log X)^A. This bound is for the restricted window; it neither improves the unrestricted exceptional results nor proves the all-prime conjecture.

**Two-divisor witness.** As before take x=(p+m)/4 for p≡1 mod 4, m≡3 mod 4. Keep two coprime positive integers s,t≤S with st|x. For a prime q>S dividing x, suppose q≡−t/s mod m and gcd(st,m)=1. Then E=x s q/t is a positive integer divisor of x²: t|x and s q|x. Set a=pE, b=p x²/E, so ab=(px)². Since s q/t≡−1 mod m, one has a≡b≡−px mod m. Thus y=(px+a)/m and z=(px+b)/m are integers producing the reciprocal identity. They are larger than x when p>m.

**Two disjointness checks.** Let M=(log X)^A, L=log log X, S=floor((log X)^δ) for fixed 0<δ<min(1,A/2), H=ceil(2S²), and B=4 lcm(1,…,S). For coprime s,t≤S their product divides the lcm. In a coprime cell p≡r mod B with r≡1 mod 4, use H≤m≤M with m≡−r mod 4st; then both divisibility and gcd(st,m)=1 are automatic. For a given m the reduced fractions t/s are distinct modulo m: equality would force m to divide ts'−t's, of absolute value strictly less than H, and equality as rationals forces (s,t)=(s',t'). For a given auxiliary prime q>M, different m still give distinct forbidden roots −m mod q. These facts together permit summing the complete two-divisor bank without counting one forbidden root twice.

**Mass.** Choose Y=exp((log X)^ε), 0<ε<1 fixed, and Z=exp(log X/L⁶). The same Siegel–Walfisz estimate as in the [baseline](https://github.com/eliottcassidy2000/math/commit/149465a8b9a3935fc96d4214045d24db0e34a24f) gives reciprocal-prime weight ((1−ε)L+O(log L))/φ(m) per named triple (m,s,t) after summing negligible errors. Uniformly in the cell, dropping φ(m) to m gives
```
Σ_(s,t≤S,(s,t)=1) Σ_(H≤m≤M, m≡−r (mod 4st)) 1/m
= [log(M/H)/4] Σ_(s,t≤S,(s,t)=1) 1/(st) + O(S²/H)
= [(A−2δ) δ²/(4ζ(2)) + o(1)] L³ .
```
For the first equality, comparing the progression to the integral has error O(1/H) independently of 4st. For the second, Möbius inversion gives the coprime harmonic double sum as (log S)^2/ζ(2)+O(log S), since the sums of (log d)^i/d² converge. Thus the expected forbidden mass is at least [(1−ε)(A−2δ)δ²/(4ζ(2))+o(1)] L⁴, uniformly in r.

**Truncation.** Keep whole auxiliary primes until the mass first passes a chosen cL⁴ below the uniform lower bound; the overshoot is at most M/Y. Take an even Bonferroni depth k=O(L⁴) with sufficiently large constant. The independent product and the first neglected elementary symmetric term give O(exp(−cL⁴)); CRT rounding in each cell is at most (1+(M+1)Z)^k=X^o(1). Since B≤4 S^S=X^o(1), summing still gives O(X exp(−c_A L⁴)). Every prime in [X,2X] belongs to a coprime cell at this scale, and p≡3 mod 4 still uses residual 1.

The extra logarithm is the second harmonic divisor register, not a fourth p-placement or an independence assumption. A naive extra fraction layer is not automatic: the hyperbola needs an actual divisor E of x² and cannot spend a named prime factor more than its available multiplicity.
