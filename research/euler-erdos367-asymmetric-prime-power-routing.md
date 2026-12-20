# Prime-power routing for asymmetric cubic-full Pell gains

The [balanced pure-power-of-five construction](https://github.com/eliottcassidy2000/math/blob/7401a1f8d5ef6b03a9634a6e08f1b0dff845ef61/research/cauchy-erdos367-pure-prime-power-pell-routing.md) extends to every positive rational ratio ρ for which 2ρ=U/V in lowest terms with 5 not dividing V. Write α=3/(2(1+ρ)), β=ρα and take L=2.1115. For infinitely many actual consecutive pairs the simultaneous lower bounds are
```
B3(N)   ≫ N^(3/4) (log N)^α / (log log N)^[α(2−2/(3L))]
B3(N+1) ≫ N^(3/4) (log N)^β / (log log N)^[β(2−2/(3L))].
```
This includes a dense set of asymmetric ratios and upgrades their third-log gains to powers of the second log. It does not prove the upper bound in Erdős #367.

## Keep the prime search on a pure prime power

Let a=2+sqrt(3), T=5^(e+1), b=v5(12U), and C=12U/5^b. Choose odd h divisible by 9 and every odd prime divisor of V other than 3, with v5(h)=b, and
```
h = (4/3) log(T)/log(a) + O_(U,V)(1).
```
The conditions are compatible (5 does not divide V); one fixed progression of h suffices. Route A, a prime, by C A ≡ 5^(e-b)−h/5^b mod 5^(e+1-b). This class is reduced. The [Banks–Shparlinski prime-power exponent](https://link.springer.com/article/10.1007/s11854-019-0060-4) gives A≪T^L. Also A≫T: the least positive representative of C A modulo T/5^b is 5^(e-b)−h/5^b, of order T. Put
```
s=12VA,   m=12UA+h=2ρs+h,   S=L_m,   S0=S/T.
```
Then m is odd, 3|m and v5(m)=e. The order-three mod-five clock and its exact valuation-one first lift give v5(S)=e+1. Trim P=X_s to P0=X_s/X_(12V). This removes exactly the fixed low-order prime powers for large A by odd LTE and costs only a constant.

## Compatibility

If q divides P0, the order of a divides 48VA, has the maximal 2-part of that number (because a^(2s)=−1), and contains A; otherwise q divides X_(12V). Its order is even and a multiple of 16A, so q≥16A−1 and q≡±1 mod A. If q|m then m=l q for bounded positive l, giving h≡±l mod A. Because h tends to infinity but h=o(A), this is impossible. The same separation by even versus odd order shows gcd(P0,S)=1.

Every odd prime ℓ|V other than 3 is excluded from m by the choice of h and coprimality of U,V; no 5 appears on the even index. The only other large prime in 2s is A. It does not divide m, and A|S would force the odd order of a mod A to divide h±12U, hence A|L_(h±12U)=O_(U,V)(T^(2/3)), impossible.

## Fixed-factor refinement (no additional constraints on h)

For the finitely many primes ℓ|12V besides 5, discard their full valuation from the odd residual S0 and call the result S1. These valuations are uniformly bounded. For ℓ≥7 dividing V, ℓ∤m, so whenever ℓ divides L_m the valuation is the fixed first-lift valuation by odd LTE (use the local order or, at a ramified prime, the direct formula). At 3 the residual is a unit since L_m≡±1 mod 3 for odd m: a≡−1 plus a nilpotent in the ramified quadratic reduction, so the sum giving L_m reduces to a unit. The residual is odd as well. Thus S1 ≍ S0. The two CRT moduli 2sP0² and mS1² now share exactly 3: one of v3(s),v3(m) is one, since 3 cannot divide both U,V and 9|h. The CRT targets t≡1+sP0² and 2t+1≡0 agree at 3, and take t at most the product. Odd LTE and the existing consecutive Pell identity produce the two disjoint residual boosts P0³ and T S1³ on the marked cube bases.

## Exponents

The calibration gives S1≍P0^ρ T^(−1/3), so the two boosts are ≍P0³ and ≍P0^(3ρ). The CRT height is t≪s² P0^[2(1+ρ)] T^(−2/3). Raising to α and β respectively shows each boost is ≫t^γ T^(2γ/3)/s^(2γ), γ=α or β. Now T≫s^(1/L), log t≍s, and log N≍t. The marked cube bases contribute N^(3/4), yielding the claimed two bounds. The exponents sum to 3/2 at first-log order; the savings in the denominator are proportional to that split.
