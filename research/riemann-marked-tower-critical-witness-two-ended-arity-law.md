# The source of a critical tower witness looks different from its carry

In the [critical fixed-size Poisson window](https://github.com/eliottcassidy2000/math/blob/f0b3aa0f67eca875bd1e69bb4b1a24ff749e3138/research/riemann-marked-tower-critical-height-poisson-witnesses.md), keep the first carry arity a and also read any fixed number of entries from **both ends** of the source arity list. Asymptotically, each of those source entries is independent and has probability j^(-ρ) at j>=2, where ζ(ρ)=2. The carry arity independently has probability a^(-ρ−1)/(ζ(ρ+1)−1). These marks are independent of the normalized Gaussian last-parked weight. Marks of different surviving witnesses are independent in the limiting marked Poisson process. The source list length itself tends to infinity among the witnesses.

In particular, the probability the first carry arity equals the first source entry tends to

    (ζ(2ρ+1)−1)/(ζ(ρ+1)−1) ≈ 0.212756.

The source alphabet and the incoming carry alphabet are both integer arities, but the named merger charges one extra factor of the arity in the latter.

## Proof

Fix a prefix and a suffix of specified lengths, with product D across their entries. Require them to occupy disjoint positions in the source list. Every such source is a unique middle ordered factor list with the two prescribed ends attached; its source weight is D times the middle weight. So its weight counting function is exactly A(x/D), where A counts all ordered lists of weight <=x, including the empty list. [Kalmár/Hwang's count](https://www.sciencedirect.com/science/article/pii/S0022314X99924678) is A(x)~C x^ρ, with the same relative error range after any fixed dilation. In the [critical activity calculation](https://github.com/eliottcassidy2000/math/blob/d04836c64c3a0ee62ed0d34d48d7a94d0664c2cf/research/riemann-marked-tower-critical-activity-gamma-product.md), replacing A(x) by A(x/D) therefore multiplies the intensity by exactly D^(-ρ) in the limit, including when the last-weight gamma variable is restricted to any fixed normal-scale interval. Prescribing a instead of summing simply retains the factor a^(-ρ−1). Those restrictions leave the same normalized Gaussian saddle, as in [the last-weight marked law](https://github.com/eliottcassidy2000/math/blob/478b9f92dc3595d200352ce3850d1e8c6adfdedd/research/cauchy-marked-tower-critical-witness-marks-gaussian.md).

For any fixed two read lengths the weights D^(-ρ) over all possible sequences sum to one, because Σ_(j>=2) j^(-ρ)=1. This proves tightness on the countable mark alphabet and shows the probability of a source too short to contain the disjoint reads tends to zero. The exact-size disjoint factorial-moment proof continues to apply with these mark restrictions; the conflict error can only decrease. Thus the marked process has product mark law as claimed. Summing the equal-arity events over j proves the zeta ratio.
