# A twin-prime mask preserves off-gap patterns but changes the middle carry

**Result.** The same bounded prime-supported mask can retain every fixed finite-complexity affine prime count with power-saving error, and every fixed-gap pair count other than gap two. The pooled middle-radix carry, including its localized version in any prescribed positive-power window, is sensitive to the mask: it is multiplied by a tunable constant, up to an error smaller than its predicted scale. This separates two kinds of input to the Hardy–Littlewood triangle argument. It is not an estimate for the true twin count.

## The independent matching model

Use [Kaczynski's 0/1/2 prime mask](https://github.com/eliottcassidy2000/math/commit/9f5aeef92c7cfc79ac5c5f56578074844b158fa6). Restrict first to primes above 7. The gap-two graph is a matching because three consecutive odd slots include a multiple of 3. On each edge independently, use (2,2) or (0,0) with probability ρ/2 each, and (2,0) or (0,2) with probability (1−ρ)/2 each. Isolated primes have weight 1. Each endpoint has mean 1, but the product on its matched edge has mean 2ρ. At ρ=0 every gap-two product vanishes identically. For distinct prime labels, the expectation of their product is exactly (2ρ)^m, where m is the number of complete matched edges in the label set.

The following general observation handles both the ordinary and the carry counts. Take a fixed nonnegative weighted list of prime-label tuples of uniformly bounded length t. Write M for the sum of its original weights, and D for the maximum total original weight incident to one matching edge (incident to either endpoint, counting a tuple only once). Changing one independent edge outcome changes the masked list total by at most 2^t times its incident weight. The sum of squared change bounds is O_t(DM): each tuple meets at most t edges, hence the sum of the edge-incidence weights is at most tM. [Bounded differences](https://www.cambridge.org/core/books/abs/surveys-in-combinatorics-1989/on-the-method-of-bounded-differences/AABA597B562BDA7D89C6077E302694FB) gives an error O_t(√(DM log X)) from the expectation almost surely along integer X for any prescribed sequence, or uniformly over polynomially many lists at each X. Take the failure probability to be O(X^−A) with A larger than the size exponent plus 2, then apply Borel–Cantelli. The cases of zero incident mass have no random error.

## Off-gap affine patterns

Fix nonconstant integer affine forms F_1,...,F_t in d variables. Require each pair difference to be nonconstant or a constant outside {−2,0,2}. Take any deterministic domain inside a box of side O(X) contained in [−O(X),O(X)]^d, and restrict to tuples where each form is prime. Weight each tuple by the product of the logs of the prime labels.

Off the O(X^(d−1)) lattice points on the collision hyperplanes F_i−F_j∈{−2,0,2}, labels meet different matching edges and all weights have individual mean 1. The expectation error is O(X^(d−1) log^t X); omitting the small primes costs the same by the nonconstant-coordinate fiber bound. That bound also gives D=O(X^(d−1) log^t X), while M=O(X^d log^t X). Thus the original and masked counts differ by

    O(X^(d−1/2) log^(t+1/2) X)

almost surely. One realization works for every fixed integer system and any prescribed countable family of domain sequences, by countable intersection (constants may depend on the system and box). If one compares with von Mangoldt instead of log-prime weights, prime powers add O(X^(d−1/2) log^t X), again by the fiber bound. This includes every fixed finite-complexity system as in [Green and Tao's formulation](https://annals.math.princeton.edu/2010/171-3/p08), and also (n,n+h) for every fixed h outside {−2,0,2}, whether or not its actual asymptotic is known. No uniformity in moving forms or in all possible domains is claimed.

## The gap-two carry does not disappear into a regular affine count

Use the [localized middle-radix register](https://github.com/eliottcassidy2000/math/blob/68a2024ef2171e51a649983278b122e81e9a8a73/research/hardy-littlewood-localized-middle-carries-power-width-rectangles.md). Put L=log X, Y=exp(√L), H=X^β for fixed 0<β<1, and take the twin starts in I=(X−H,X]. For each twin start p and prime ℓ in (Y,X/Y] dividing p+1, give the tuple (p,p+2,ℓ) coefficient v_ℓ(p+1) log ℓ. Call the original sum C_I and its masked version C_I(ρ). One can also keep only a fixed number of carry depths by truncating the valuation throughout.

For sufficiently large X, the radix ℓ is separated from the endpoint labels by more than two. The tuple's one complete matched edge is exactly {p,p+2}. Thus

    E C_I(ρ) = 2ρ C_I.

Each endpoint edge occurs at only one twin start and carries total weight at most log(p+1). For a radix edge {ℓ,ℓ+2}, each radix divides at most H/Y+1 of the center integers, and charges at most log(X+1) per center. Hence M=O(HL) and D=O((H/Y+1)L). The same incidence bound yields

    C_I(ρ) = 2ρ C_I + O(L^(3/2) √(H(H/Y+1)))    almost surely.

This error is o(H/L^A) for every fixed A. The proof works uniformly over polynomially many windows contained in [cX,X], with fixed c>0 and widths at least X^β, using the width of each window on the right. It also applies to [2,X] with H=X on discarding starts p≤2X/Y first: restoring them costs O((X/Y+1)L) deterministically in either tape, since each center contributes at most its log times 8. At ρ=0 the actual masked carry is exactly zero without any estimate.

This explains why the [nested-prefix ratio](https://github.com/eliottcassidy2000/math/blob/5f76d28751ff140d22e8ba32d2abf80f328b0b66/research/hardy-littlewood-nested-prefix-ratio-power-width.md) still requires an estimate with the literal gap-two endpoints. The forms ℓ,aℓ−1,aℓ+1 retain a constant difference two even with a fixed; letting a vary does not remove it. The ordinary affine statistics above, even augmented with every other fixed-gap count and the inherited one-point progression estimates, cannot distinguish the ρ=0 tape from true prime data at their stated precision. Testing the carry at its predicted H/log X scale does distinguish it if the conjectural positive main term holds. The masks do not have the arithmetic identities of Λ, and therefore do not exclude a proof that uses those identities or the actual marked counts.

## Finite check

For primes below 1800, the matching above 7 has 54 edges. For starts 101 through 1699, the exact local expectation was checked at ρ=0,1/4,1/2,3/4,1 on all actual prime pairs at gaps 2,4,6,8,10,12,18,24,30 and on the 26 actual carry triples with prime radices 11 through 53. This gives 3,745 checks. For each tuple enumerate the four outcomes per incident edge, with integer probability numerators (j,j,4−j,4−j) over denominator 8 at ρ=j/4. This verifies the local factor and does not test the infinite asymptotic.
