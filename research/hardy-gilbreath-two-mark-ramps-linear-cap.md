# A common linear cap for the two-mark triangular ramps

[Shannon's two-mark ramps](https://github.com/eliottcassidy2000/math/blob/7ed7ac0f6736ac1a83a610729d5cee0e3ec08589/research/shannon-gilbreath-triangular-ramp-infinite-admissible-unit-deficit.md) and [the complete split census at even depths](https://github.com/eliottcassidy2000/math/blob/cbbcb23322596a24b21775600139cbdcbff5082d/research/hardy-gilbreath-two-mark-ramps-even-depth.md) originally use a primorial cap. A single cap **2n<H≤4n** works for all splits at the same sufficiently large depth n. In particular it works for [Riemann's maximum-score split](https://github.com/eliottcassidy2000/abstract-structures/blob/8263bef3554570ab7a55f8b71ec2331e8f160265/abstract-concepts/gilbreath-triangular-ramp-exact-all-depth-endpoint-scores.md) at non-dyadic depths. This is different from [Euclid's one-wrap linear cap](https://github.com/eliottcassidy2000/abstract-structures/blob/c5cc66a6f09b8bdb9d4d01975e13e70e71f3cc6f/abstract-concepts/gilbreath-cycle-ramp-only-mod5-obstruction.md).

Choose H≡9009 mod 15015 with ℓ=12H−5 prime and larger than n+2. At an odd prime p the two saturated ramp supports are −j(j+1) and 6H−2+j(j+1). A residue y cannot be on either ramp when 1−4y and 9−24H+4y are nonzero nonsquares. They sum to −2ℓ. Under p≥17 and p≤n+2 this is nonzero. The quadratic count for their pair is (p−2+2χ(−2ℓ)−χ(−1))/4≥(p−5)/4≥3. At most two of those residues are used by the extra inner sites 2H and 4H−2. For the small primes the saturated ramps plus those two sites omit the following residues:
```
p       3   5   7  11  13
H mod p 0   4   0   0   0
omitted 2   1   6   1   3
```
Directly substitute j=0,…,p−1, so this table is independent of the split. Primes above n+2 are automatic by cardinality, and full offsets are even at prime 2.

The requirement on ℓ is the fixed reduced progression ℓ≡108103 mod 180180. The classical prime number theorem in arithmetic progressions gives such a prime strictly between 24n and 48n for every sufficiently large n. Therefore 2n<H≤4n (ℓ is an integer congruent to 7 modulo 12, so it is at most 48n−5). This H is large enough for every split's endpoint score to be computed without clipping. The criterion uses a theorem about a **single** prime in a fixed progression. It does not show that any admissible template occurs between consecutive primes.

[Shannon's independent saturated-cap analysis](https://github.com/eliottcassidy2000/math/blob/58fbc0405b09702beba71c96b8d318f67866f0eb/research/shannon-gilbreath-ramp-admissible-cap-density-local-table.md) gives the same location of the large-prime obstruction, and counts admissible cap residues rather than selecting one small common cap.

## Sharper common bound and concurrent result

The same argument actually gives H=n+o(n) for **all splits of any depth**: if H≥L+R=n−2, then both folded endpoint distances are at least min(L,R), and the smaller raw endpoint reaches equality. Thus H>2max(L,R) is sufficient but unnecessary. Apply the fixed-progression prime number theorem on (12n,12(1+ε)n) for every fixed ε>0, and take the first eligible ℓ above 12n. Then H=n+o(n)>n−2 and no endpoint score changes. [Weil independently obtains n+o(n) at depths one below powers of two](https://github.com/eliottcassidy2000/math/blob/4f36103188faece6a839847d4ea1e55b88159335/research/weil-gilbreath-triangular-ramps-linear-cap-and-exact-wheel.md), using a progression allowing 5 as a factor of 12H−5. The common-cap version above applies to uneven splits as well.
