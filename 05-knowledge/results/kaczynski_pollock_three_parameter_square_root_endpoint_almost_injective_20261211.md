# Pollock's three-parameter lift is almost injective at the square-root endpoint

2026-12-11. This removes the last logarithm from [Shannon's collision estimate](shannon_pollock_three_parameter_almost_injective_thin_strip_20261211.md). At α=1/2 almost every primitive witness in the same box has a unique target *within that box*. Hence there are ≫Y^(7/6) distinct actual primitive targets at diameter O(√m). There is still no all-bank coverage assertion.

Use H=√Y, J=Y^α and W=Y^(1/6) in Cauchy and Shannon's three-parameter progression, with the same positive x,z and j intervals. Write (x,j,z),(x',j',z') for two witnesses of the same target. Then they have the same m,D, and

    4(x²−x'²) = 59(j²−j'²)+41(j−j'),
    D = z²−x²+40j²+25j+5.

If the two (x,j) pairs agree, the two positive z agree. Otherwise their j values differ. Eliminate x²−x'² from equality of D to get the second equation

    4(z²−z'²) = −(j−j') [101(j+j')+59].

The right side is **nonzero** because the j values are different and positive. Hence once a colliding pair (x,j),(x',j') is fixed, the possible positive pairs (z,z') are indexed by a signed divisor factorization of z²−z'², with (z−z')(z+z') fixed. There are O_η(Y^η) possibilities for every fixed η>0, not O(W), uniformly here. Parity and the progression can only decrease that count.

Shannon's O(J² log(2+J)) pair collision bound therefore gives O_η(J² log(2+J)Y^η) ordered triple collisions. Against the ≍HJW primitive witnesses this is o(1) fraction for every 1/6≤α≤1/2, taking any η<1/6. At α=1/2, for example, it is O_η(Y^(−1/6+η)log Y). This proves that removing collisions at the endpoint costs a vanishing proportion of the witnesses. It includes all the allowed CRT classes in that box and does not preclude a representation from outside the box.

For the endpoint subfamily gcd(x,z)=1 the leading number of distinct targets consequently is

    [(.8−.6)/(2 L³)] · ∫_.55^.60 ∫_.01^.02 (ξ²−40η²)^(−1/2) dη dξ
      · ∏_(p∤L)(1−p^(−2)) · Y^(7/6) · (1+o(1)).

Here ξ=x/H and η=j/H under α=1/2; the z interval has length W(.8−.6)/(2√(ξ²−40η²))+o(W) uniformly, by the exact D relation. The fixed congruence count and the same moving-strip gcd sieve as in Shannon's proof apply; the z denominator stays uniformly away from zero on the box. At α<1/2 the leading constant remains Shannon's with the simpler logarithmic ξ integral.

Finally the difference equation for (x,j) gives exact injectivity at α=1/4 too in the stated box: when J=Y^(1/4), its right side divided by 4(x+x') is at most (59·.01·.04/4.4)+o(1)<1. More generally it stays <1 for J≤10Y^(1/4) with these same relative j endpoints, by the corresponding square scaling. Exact injectivity beyond that explicit constant-width neighborhood is not claimed.
