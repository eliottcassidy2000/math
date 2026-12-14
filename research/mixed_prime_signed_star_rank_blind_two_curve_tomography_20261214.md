# Two controlled star curves recover the signed sheet bank, without knowing its rank

The [one-bit inverse for unsigned stars](https://github.com/eliottcassidy2000/math/blob/9f181cc3814f47ba96260329f5fc5e44f4161109/research/mixed_prime_sheet_bank_inverse_from_star_denominator_parity_20261214.md) and the [unsigned rank-blind inverse](https://github.com/eliottcassidy2000/math/blob/78986dbaacea8d56479eb94f3dffbbadd59bab16/research/mixed_prime_rank_blind_star_curve_inverse_20261214.md) do not separate two sign groups. Here one extra, deliberately marked control sheet separates them by a ratio, rather than by an ambiguous factorization of one histogram.

**Theorem.** Suppose an unknown finite bank is split into positive A and negative B singleton shifts. Observe its exact normalized center-cost curve on the integers, then observe the normalized curve after appending one known prime greater than every old sheet, with positive sign. These two curves determine A and B individually in the chosen center orientation. Neither rank need be given. This is a statement of sufficiency, not a claim that two curves are necessary.

## 1. Cancel the common factor by changing just one side

For a finite set J put
```
P_J(x)=∏_{p∈J}(1+x^p),
G_J(x)=Σ_{S⊂J} x^(Σ_{p∈S}p−max S),
```
with the residual of the empty subset zero. For the observed curve C(c), set K_c=[C(c+1)−2C(c)+C(c−1)]/2. The [signed-star norm formula](https://github.com/eliottcassidy2000/math/blob/9c066f780d7e94440cd3de96360dd44e5159b69a/research/mixed_prime_signed_singleton_stars_exact_denominator_obstruction_20261214.md) gives the probability Laurent polynomial
```
K(x)=Σ K_c x^c=2^(−|A|−|B|) G_B(x)G_A(x^−1).
```
The new largest sheet appends P_A to G_A: a subset that uses this sheet drops exactly that new maximum, and its residual is an arbitrary old subset sum. If K⁺ is the new probability histogram, the observable rational function
```
D(x) = (2 K⁺/K)(x^−1)−1 = P_A(x)/G_A(x)
```
cancels the untouched negative factor. The 2 is essential: both physical costs were normalized in their own banks. The large control sheet does not enlarge the hidden residual window beyond the old total prime sum.

## 2. Recover every positive prime, including its largest

Let a=|A|. From D(0)=1/(a+1) get a. Suppose a prefix U of k increasing positive primes has already been reconstructed. Define
```
P=P_U, H=G_U+(a−k)P, D₀=P/H.
```
If q is the next hidden prime, the first nonzero coefficient of D−D₀ is at degree q, and equals (k+2)/(a+1)^2. Indeed, through degree q, P_A adds x^q to the baseline P, whereas G_A adds (a−k−1)x^q to H: precisely the later possible maxima can leave q in their residual. Taking the difference over the common denominator with constant term (a+1)^2 gives that coefficient. Equivalently, the first nonzero coefficient of the polynomial P_A H−P G_A has degree q and integer coefficient k+2. This holds for k=0 and for the largest prime k=a−1. It uses no uniqueness of subset sums.

## 3. Recover the negative side, including the invisible singleton

Divide K by G_A(x⁻¹) and multiply by 2^a to get 2^(−b)G_B, where b=|B|. When this is nonconstant its leading coefficient is exactly 2^(−b): the top residual comes only from the full subset. Thus b is recovered. The elementary unsigned peeling rule recovers all but the largest negative prime: after subtracting the known nonempty subsets with their multiplicities b−j, where j is the largest selected index, the next smallest unresolved exponent is precisely the next prime. To get the last prime use the negative tail of the original cost:
```
lim_{c→−∞} (C(c)+c) = Σ_{p∈B}p + 2E(max of a fair subset of A).
```
The expectation is known from A. The constant histogram case gives b=0 or b=1; the same exact tail distinguishes the empty bank from a singleton and recovers the singleton value. So ranks are never assumed.

## Structure and scope

A controlled change to only one factor turns an inverse convolution into an identifiable ratio. The leading-term calculation remains exact even if many subset sums coincide. This is a finite inverse theorem about marked cycle-type trades; it is not a reconstruction algorithm for Scholze's absolute shtuka or a solution to an Erdős problem.

## Hybrid flag protocol with a smaller and a larger control

Assume a known available prime u lies below the old bank and a known prime r above it, and the negative group B is not a singleton. From the original full-denominator flag curve and the curves after adding u or r separately on the positive side, take integer second differences modulo two to get the integer histograms H,H_u,H_r over F₂. This follows because the physical raw numerator has second difference twice the height multiplicity; the full-denominator flag is the raw numerator divided by two, modulo two.

The two control identities are G_{A+u}=2+(1+x^u)(G_A−1) and G_{A+r}=G_A+P_A. Thus modulo two,
```
G_B = H_u/(1+x^(-u)) + H,
G_A(x^(-1)) = H/G_B,
P_A(x^(-1)) = (H_r+H)/G_B.
```
These are exact polynomial divisions. G_B is nonzero by the signed-star denominator theorem. The [unsigned top-degree bit decoder](https://github.com/eliottcassidy2000/math/blob/9f181cc3814f47ba96260329f5fc5e44f4161109/research/mixed_prime_sheet_bank_inverse_from_star_denominator_parity_20261214.md) recovers all but the maxima from the separated G factors; constant 1 denotes an empty class and zero denotes a singleton. The degree of P_A gives the positive prime sum and resolves that maximum, even for a singleton. One exact negative-tail cost then gives the negative prime sum and resolves the other maximum. No flag-only recovery is asserted with a negative singleton. The small control separates factors; the large one reveals the positive total.

Exact coefficient checks: for all 716 signed subbanks of size at least two of the first six primes, with control 17, the ratio identity and all 1,452 greedy positive-prime steps held. For the flag formulas, the 530 eligible signed subbanks of the first six odd primes all matched the Laurent product using controls 2 and 19.
