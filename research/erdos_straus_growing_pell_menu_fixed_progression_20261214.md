# The growing Pell union law within a fixed prime progression

Fix m≥4, L≥1 and a reduced class r mod L. Let X be the seed cutoff for the first nonordinary Pell rung, and take 0<δ<2/9, H=floor(X^δ). Retain the first-rung events with S≥X and named scale g|S, g≤H. **Conditioning on P=r mod L leaves their leading union probability unchanged:**
```
Pr(at least one retained event | P=r mod L)
 ~ δ C_m log X / (2m⁶ X²),
 C_m = Π_(ℓ∤m) (1+ρ_ℓ/ℓ²),    ρ_ℓ=# roots of B(B+1)(B+2)=1 mod ℓ.
```
This holds for Haar profinite units. It also holds among actual primes T<p≤2T in that progression when the corresponding row threshold K→∞ is bounded by a fixed power of log T. It does not say the unrestricted union has the same leading coefficient as its first moment, or establish any first-witness statement.

## Conditional first moment in the restricted menu

Write S=gb, B=m²S, q=F(B)=B(B+1)(B+2)−1. Given r mod L the event mass is w(g,b)/φ(q), where
```
l=gcd(q,L),    w(g,b)=φ(l) [−mg(B+1)² = r mod l].
```
This is the [fixed-progression CRT read](https://github.com/eliottcassidy2000/math/blob/af71a4c5dfccb22975cbcbe0772ed5edac28218c/research/erdos_straus_pell_tail_fixed_crt_conditioning_20261214.md). Expand q/φ(q)=Σ_(d|q squarefree) 1/φ(d). For one fixed d put D=lcm(d,L). In each named residue pair (a,c) mod D, the summatory count up to Y≥X is
```
# {g≤H, g=a mod D, b=c mod D, gb≤Y}
  = (Y/D) Σ_(g≤H,g=a mod D) 1/g + O(H)
  = Y log H / D² + O_D(Y+H).
```
Equivalently, summing (gb)^(−3) over gb≥X in that pair yields log H/(2D²X²)+O_D(X^(−2)+H X^(−3)); this follows by partial summation of the same count on [X,∞), including its lower boundary. Replacing 1/q with 1/(m⁶S³) gives a lower-order error for fixed d, since q=m⁶S³+O_m(S²).

On each product fiber ac mod D with d|F(m²ac), multiply the two coordinates by u and u⁻¹ for any unit u mod D. The residue −ma(B+1)² then runs evenly over the units mod l; the share that equals r is 1/φ(l). Exactly as in the full-menu result, the CRT factor cancels **for each d**. The leading density for this term, summed across residues, is ρ(d)φ(d)/D₀² with D₀=d, since the residue restriction lifted from d to D. After multiplying by 1/φ(d), the Euler coefficient is ρ(d)/d². This proves the matching conditional and unconditional leading contribution for every fixed finite set of d.

To remove that finite restriction, note that the omitted nonnegative conditional terms are at most φ(L) times the corresponding unconditional terms, term for term and at the same Y,H cutoffs. The [unconditional growing-menu first moment](https://github.com/eliottcassidy2000/math/blob/9892afc4d7064f633a68c755121a5f74b3bd032e/research/erdos_straus_cubic_pell_growing_scale_haar_tail_20261214.md) has leading coefficient C_m. The finite coefficients increase to C_m. Taking X→∞ and then increasing the finite d cutoff makes the normalized remainder arbitrarily small. Thus no conditional uniform estimate in d is required.

## From mean to union, then to actual primes

An intersection conditioned on r mod L is at most φ(L) times its unconditional Haar mass. The [resultant and common-modulus pair estimate](https://github.com/eliottcassidy2000/math/blob/9892afc4d7064f633a68c755121a5f74b3bd032e/research/erdos_straus_cubic_pell_growing_scale_haar_tail_20261214.md) therefore stays o(X⁻² log X) after conditioning, so Bonferroni gives the conditional union law.

For prime transfer truncate to X≤S≤X² first. As in the [unconditioned prime proof](https://github.com/eliottcassidy2000/math/blob/2daac9bf4315bbaf30eb01d467ffdfe8919ebc76/research/erdos242_growing_nonbasic_pell_tail_on_primes_20261214.md), the single and pair moduli are polylogarithmic in T, and ordering is automatic for all retained rows. Intersecting with r mod L increases each modulus by a factor at most L. Siegel–Walfisz still transfers the marginal sum; Brun–Titchmarsh still bounds the pair sum. Normalizing by the number of primes in that progression multiplies errors by only O_L(1), since L is fixed. Likewise the discarded-row contribution above X² is O_L(1) times the corresponding unconditional prime upper bound and is negligible. This proves the exact restricted constant within each fixed progression.

In particular taking r=3739 mod 4895 selects primes already bearing the first nonordinary double for large T. Within those primes the chance of an additional, distant double in this menu has the same leading constant as in the full prime population. This does not assert independence of the individual cylinders.

## Archive comparison

The [divisor carrier card](https://github.com/eliottcassidy2000/abstract-structures/blob/32b5b4ccd9cb88f9f14e892c93902201070d0845/abstract-concepts/divisor-fiber-counts-versus-selected-reads.md) separates available support from selected reads. The cutoff is asymmetric (g small, b large), yet the harmonic count is asymptotically even in each fixed residue on the short leg. That is why the residue-balance calculation from the full tail transfers without also needing symmetry of the two leg lengths. For an exact residue-level check, use the 1,560-case replay in the fixed-progression CRT read above.
