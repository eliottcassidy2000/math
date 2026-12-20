# Two large-prime reads favor the larger carrier, but a growing wheel reverses the comparison

In the [length-23 erosion law](https://github.com/eliottcassidy2000/math/blob/62e80d3875322e285e11c8708691f66c1ed7fc14/research/gilbreath-cap-nine-carrier-exact-erosion-law.md), the independent-site threshold is sqrt(2)−1. The genuine CRT wheel version has a simpler **number-of-primes** threshold. For any fresh prime bank above the carrier diameters and 31, zero or one prime gives a tie. Exactly two or three primes strictly favor the 32-site carrier. But letting the bank grow through all primes above any fixed starting cutoff eventually favors the 30-site carrier.

## Finite differences reduce the signs to positive factors

For length 23, subtract the 30-site from the 32-site coefficient vectors in the linked note. The difference of fresh phase counts is exactly

    −F(27) + 4F(28) − 4F(29) + F(31),
    F(t)=∏_p(p−t).

Write Δ for the forward difference in t. This is (2Δ²+4Δ³+Δ⁴)F(27). Set X_p=p−31, which is positive and at least 1. Expanding F(27+x)=∏_p(X_p+4−x) in elementary symmetric products of the X_p, it suffices to test the scalar monomials (4−x)^r. The coefficient multiplier on that monomial is

    −4^r + 4·3^r − 4·2^r + 0^r,

with the constant interpreted as 0 by evaluation on the constant monomial. This multiplier is zero at r=0 and 1, equals 4 at r=2 and 12 at r=3. It is not always positive: for example it is negative at r=5. Consequently positivity does not follow term by term for an unrestricted number of fresh primes. Instead the exact classification of the sign for large banks must retain their magnitudes, as in the product test below.

## The small-bank and growing-bank conclusions

For exactly two primes, the preceding expansion gives difference +4, independently of their values. Zero and one prime give zero because F is affine. For exactly three primes the difference is 4Σ_p(p−31)+12>0. On the other hand, as the bank expands through all primes above any fixed starting cutoff, F(28)/F(27), F(29)/F(27) and F(31)/F(27) all tend to zero by the fixed-shift prime product. Thus the same difference divided by F(27) tends to −1, so sufficiently large banks favor the **30-site** carrier. In particular the two-prime winner is reversed again along the genuine wheel, not just under artificial Bernoulli thinning.

More generally let r_p=1/(p−27). Then the exact sign test after dividing by F(27) is

    −1 + 4∏(1−r_p) − 4∏(1−2r_p) + ∏(1−4r_p).

For a family of banks with minimum prime tending to infinity and Λ=Σ r_p tending to a fixed positive number, each product tends to exp(−cΛ) since Σ r_p²≤(max r_p)Λ→0. The sign therefore eventually agrees, away from the crossing, with the Bernoulli sign at q=exp(−Λ). The threshold in this genuine sparse-prime limit is Λ=log(1+sqrt(2)). This explains when the Bernoulli proxy is asymptotically valid even though a single prime excludes at most one named site in the large-prime frame.

The conclusions concern exact wheel phases on the two fixed supports, not actual consecutive primes.
