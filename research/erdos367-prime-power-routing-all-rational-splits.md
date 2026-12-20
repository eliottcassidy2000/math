# The pure-five Pell routing works for every rational split

[Euler's asymmetric routing](https://github.com/eliottcassidy2000/math/blob/2029d8a3966e44056d3fa705e163c5db3968806e/research/euler-erdos367-asymmetric-prime-power-routing.md) gives simultaneous cubic-full gains when the denominator of 2ρ is coprime to 5. The restriction can be removed without worsening the Linnik exponent. For **every rational ρ>0**, set
```
α = 3/[2(1+ρ)],   β = ρα,   L = 2.1115.
```
Infinitely many actual consecutive pairs satisfy the same simultaneous bounds
```
B₃(N)   ≫_ρ N^(3/4) (log N)^α / (log log N)^[α(2−2/(3L))]
B₃(N+1) ≫_ρ N^(3/4) (log N)^β / (log log N)^[β(2−2/(3L))].
```
This is an extension to all rational splits, not the #367 upper bound and not an assertion for irrational ρ.

## Put the denominator in the congruence, not in the even clock

Write 2ρ=U/(5^v V₀) in lowest terms, with v≥1 and 5∤V₀. The case v=0 is Euler's. Let a=2+√3 and T=5^(e+1). Choose an odd integer h divisible by 9 and each odd prime factor of V₀, prime to 5, satisfying
```
h / 5^v = (4/3) log(T)/log(a) + O_ρ(1).
```
Choose a routed prime A in the reduced class
```
12 U A + h ≡ 5^(e+v) (mod 5^(e+v+1)).
```
Set s=12 V₀ A and m=(12 U A+h)/5^v. Then m=2ρs+h/5^v is an odd integer, v₅(m)=e, and 3|m. In particular 5 is *not* forced into s. The order-three clock mod 5 gives v₅(L_m)=e+1 as in [the original prepromotion proof](https://github.com/eliottcassidy2000/math/blob/206095b416d7d24d104121aba37c7617c943c12f/research/erdos367-balanced-cubic-third-log-gain.md).

## Remove the new collision without changing the exponent

The displayed residue implies every candidate A≫_ρ T: 12UA as a positive integer is at least the least positive residue 5^(e+v)−h. The only new issue is eliminating A|L_m. If that happens, the odd order of a mod A divides m and A−1 or A+1, so divides h+12U or h−12U. Thus A divides the fixed-in-this-rung integer
```
L_(h+12U) · L_(h−12U) ≪_ρ T^(4·5^v/3).
```
Use e large enough that both indices are positive and odd. The integer on the left has only O_ρ(1) distinct prime divisors of size ≫_ρ T.

Instead of searching one class, take a **fixed number of extra base-five digits** of the routing modulus. The original reduced class then splits into 5^D disjoint reduced classes modulo 5^(e+v+1+D). Choose D depending on ρ so there are more classes than exceptional primes. The [Banks–Shparlinski prime-power bound](https://link.springer.com/article/10.1007/s11854-019-0060-4) supplies one prime in each, all ≪_ρ T^L; at least one is outside the exceptional packet. This proves the required A∤L_m at the original exponent. The extra digits cost a constant factor in height, not a new power of T.

## Verify the shared rung and gain

Let P₀=X_s/X_(12V₀), removing the fixed low-order block as in Euler's argument. For large A, every remaining prime q has order divisible by 16A, hence q≥16A−1 and q≡±1 (mod A). If m=ℓq, then ℓ is bounded for fixed ρ and 5^vℓq=12UA+h would give h≡±5^vℓ (mod A), impossible for growing h=o(A). These primes do not divide L_m by the even/odd order separation. Also A∤m since A∤h, and we already chose A∤L_m.

Trim from L_m/T only the primes dividing 12V₀, producing S₁≍_ρ L_m/T. This costs a bounded factor: the odd primes dividing V₀ other than 3 do not divide m by the choice of h and coprimality with U; at 3 and 2 the odd-clock value is a unit. Exactly as before gcd(2sP₀²,mS₁²)=3, since one of v₃(s),v₃(m) is one, and the two affine targets agree there. The CRT gives the two marked boosts P₀³ and T S₁³ on actual consecutive pairs, independent of their respective existing cubes. The calibration gives S₁≍_ρ P₀^ρ T^(−1/3) and therefore t≪_ρ s² P₀^[2(1+ρ)] T^(−2/3). With T≫_ρ s^(1/L), log t≍_ρ s and log N≍t, this is the claimed bound.

The proof uses [shared-clock compatibility](https://github.com/eliottcassidy2000/math/blob/111a4d6a53b3c79553a29b292d3451095d0c00d0/research/euler-erdos367-mixed-Pell-clock-exact-local-transfer.md) and [bounded exceptional packets rather than single-lane routing](https://github.com/eliottcassidy2000/math/blob/dec1d48e753defb37729eabc72170f0b5afa9f40/research/heraclitus-armstrong-squarefree-packets-conflict-graph-height.md). The fine digits are a way to avoid known collisions while keeping the same coarse 5-valuation.
