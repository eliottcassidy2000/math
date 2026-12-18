# Exact periodic avoidance banks for Pollock cubics

[Zhuang–Li–Cai–Yang on Erdős #361](https://arxiv.org/abs/2612.28414) determines the asymptotic extremum for arbitrary subsets of an integer interval avoiding one target sum, by retaining marked safe sets in finite-group quotients. Here is a separate exact problem inspired by that method: take a fixed periodic set of *indices of one figurate family*, and require its distinct-value subset sums to avoid every sufficiently large target in a fixed progression r mod q. The target progression is fixed, the number of summands is unrestricted, and the quantity optimized is periodic index density.

## Exact criterion and optimizer

Let f be any integer-valued polynomial eventually positive and strictly increasing, and B a nonempty union of residue classes of indices. Let g be the gcd of its tail values f(n), n in B. Its distinct-value subset sums include all sufficiently large multiples of g and no other integers when the bank has only positive indices as here. In general discard initial n where f(n) is not positive or strictly increasing; any finite deletion has no effect on the tail gcd.

To see this, choose a single permitted progression and let g0 be the gcd of its values. Divide its polynomial by g0. The resulting polynomial on the progression parameter is integer-valued on all of Z: integer values on consecutive sufficiently large inputs imply integer Newton coefficients and then integer values on all inputs. The [Graham completeness theorem](https://mathweb.ucsd.edu/~ronspubs/64_04_polynomial.pdf), Theorem 1, applies because the leading coefficient is positive and the gcd is 1; it works after shifting the progression to discard any finitely many terms. Thus the chosen progression supplies all large multiples of g0. The other progressions recur modulo g0: for a denominator D clearing the coefficients of f, Dg0 times the index modulus is a period of the index label and f(n) mod g0. Their labels generate the subgroup of multiples of g in Z/g0. Every label in that subgroup is attainable by a finite distinct set of the other indices: use repeated *residues* but choose new indices, because every residue used occurs infinitely often. Keep one such set for each label, then complete with the chosen progression. Strict increase on positive indices for the five families guarantees distinct values.

The progression r mod q meets gZ infinitely often iff gcd(g,q) divides r. Equivalently, a nonempty avoiding bank must satisfy p^k|f(n) for every admitted index, for at least one p|q with k=v_p(r)+1≤v_p(q). Conversely each such prime-power-zero bank avoids the entire marked progression. Thus the exact maximum periodic density is the maximum of the p^k-zero densities over these eligible primes (zero if the list is empty). Up to equality as periodic sets, the optimizers are precisely the zero banks that attain this maximum: containment of one periodic set in another of equal density forces equality. A finite exceptional prefix of a bank can be dropped without affecting the density. We use v_p(0)=infinity.

## All five zero-bank densities

| Family | p=2 | p=3 | Other primes |
|---|---|---|---|
| Tetrahedral | 3/4 at k=1; 5/2^(k+1) at k≥2 | 3^(−k) | 3p^(−k) |
| Octahedral | 2^(−k) | 3^(−k) | (2+χ_p(−2))p^(−k) |
| Cube | p^(−ceil(k/3)) | same | same |
| Icosahedral | 3/4 at k=1; 5/2^(k+1) at k≥2 | 2/3 at k=1, 3^(−k) at k≥2 | 5^(−k) at p=5; (2+χ_p(−15))p^(−k) for p>5 |
| Dodecahedral | 3/4 at k=1; 5/2^(k+1) at k≥2 | 3^(−k) | 3p^(−k) |

Use T=n(n+1)(n+2)/6, O=n(2n²+1)/3, C=n³, I=n(5n²−5n+2)/2, D=n(3n−1)(3n−2)/2. Away from 2 and 3, the only possible repeated active root is I modulo 5, but its quadratic factor there is the nonzero constant 2. Else count distinct roots and lift each uniquely. Modulo 3, the tetrahedral numerator has exactly one of three consecutive factors divisible by 3, and the octahedral numerator has three simple roots; division by 3 moves the precision up one. For dodecahedra only the factor n matters at 3. For icosahedra the repeated quadratic root n≡2 mod3 contributes exactly valuation 1: writing n=2+3t changes its quadratic value from 12 by a multiple of 9. Cubes are immediate.

At 2, T, I and D share a stronger common profile than parity. For I and D write the numerator nQ(n); Q has one even and one odd 2-adic root, both simple, and the even root α satisfies α≡2 mod4, because Q(2) is divisible by 4 while Q(0)=2. For even n, exactly one of n and n−α has valuation 1. For k≥2, their even zero set is therefore the two classes n≡0 or α mod 2^k. For odd n a single class near the odd root survives mod 2^(k+1). At k=1 all even n work and a quarter of all n come from the odd root. For T the same proof takes the roots −2 and −1 of (n+1)(n+2). For O the factor 2n²+1 is odd, and cubes again are immediate. Thus for targets restricted to odd integers, the unique maximizing periodic banks preserve exactly the even figurate values, with densities 3/4, 1/2, 1/2, 3/4, 3/4 in the table order.

## Where the sources meet, and where they do not

The [Hexagon preprint on Lichtenbaum's formula](https://hexagonmath.org/2612.03275v1) claims a special-value identity including the 2-primary Betti lattice factor. This note does not verify that claim. The transferable design question is whether a quotient erases the very local invariant that carries the obstruction. Here the entire marked target is rejected by one prime-power quotient, and the prime 2 has a sharply different profile from the generic primes. Neither that profile nor Graham completeness is a zeta-value argument. This differs from Erdős #361 as well: no arbitrary finite-index extremizer or fixed Pollock summand bound is proved.
