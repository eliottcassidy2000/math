# 27 versus 125: the same cube depth, different retained channels

Start with the [Pythagorean 27-site clock](https://github.com/eliottcassidy2000/math/blob/0ebadd95aac5b87376a61e3b18d3eb02e2c54663/research/collatz-moore-clock-pythagorean-jump-law.md), [the 3-to-5 Petersen/Platonic dictionary](https://github.com/eliottcassidy2000/math/blob/8605cb13f9dc25b5ea5984e33aa29d996a0e7e3f/research/moore-platonic-3-to-5-and-marked-pythagorean-ports.md), and [the Moore-57 quinary checksum](https://github.com/eliottcassidy2000/math/blob/79386957ef5601f30ff9fbcfce952df671b67837/research/cauchy-moore-five-adic-global-sum-and-port-checksum.md).

## The planar clock and the spectral channel

For a p^m-cycle take L_m=Z_p^(p^m). Over Q_p use the usual conductor blocks: level 0 consists of constants, level j of vectors periodic modulo p^j whose sum over each fiber to p^(j−1) is zero. Let D_m be the sum of the full integral lattices within these blocks. They are the cyclic shift's rational conductor components; the undirected adjacency groups its conjugate eigenvalues in the same blocks. No splitting into individual cyclotomic eigenlines is intended.

Summing over the p-to-one fibers maps L_m onto L_(m−1); its kernel is the full top conductor lattice. Each lower block is lifted by repeating its coordinates, so the summation sends the lower lattice sum onto pD_(m−1). Thus L_m/D_m ≅ L_(m−1)/pD_(m−1). In Smith coordinates this increments every exponent in the previous rank, including the zeros. At exponent m=3 there is one order-p³ channel, p−1 order-p² channels and p²−p order-p channels. The deep channel is coordinate sum modulo p³: all nonconstant blocks sum to zero and the constant block sums to multiples of p³.

| Carrier | Gluing quotient at the indicated prime |
|---|---|
| Planar degree-two C27 at 3 | Z/27 ⊕ (Z/9)^2 ⊕ (Z/3)^6 |
| Planar degree-two comparison C125 at 5 | Z/125 ⊕ (Z/25)^4 ⊕ (Z/5)^20 |
| Actual degree-three Moore graph Petersen at 5 | Z/5 |
| Hypothetical degree-57 Moore graph at 5 | Z/125 plus order-5 channels only |

For Petersen use eigenvalues 3,1,−2 ([Hoffman–Singleton](https://people.orie.cornell.edu/dpw/orie6334/HoffmanS60.pdf)). The constant projector divides the sum by 10. After an integral centering at five, the remaining eigenvalue difference 3 is a unit, so either centered projector is integral. Conversely every exact eigenspace sum has coordinate sum divisible by five. The last row uses the separate Moore-57 checksum theorem. Thus 27 and 125 can be the same kind of deepest checksum, but the middle channels are different. Petersen has 10 vertices, not 125.

## Pollock folds at the third digit; the Fermat offset does not

On the marked Pythagorean port take a Euclid parameter t=p u. Then (1+t²)/(1−t²)=1+2p²u² modulo p³. On its p² inputs this has fibers 3,6 at 27 and 5,10,10 at 125; it is not the full clock step.

For the [octahedral Pollock polynomial](https://github.com/eliottcassidy2000/math/blob/8605cb13f9dc25b5ea5984e33aa29d996a0e7e3f/research/pollock-five-families-exact-all-moduli-local-bases.md), O(x)=(2x³+x)/3, the simple critical classes modulo 5 are ±2. Lift either to O'(α)=0 over Z_5. The exact third-digit expansion is O(α+5u)=O(α)+50αu² mod125, so this is the same square fold as the marked Pythagorean port up to a unit and translation. The three regular classes x=0,±1 mod5 contribute one preimage each on their respective distinct value classes. The two critical classes land in the ±1 value classes and each adds fibers 5,10,10. Hence the whole O mod125 histogram is 50 empty values, 69 singleton fibers, two size-6 fibers, four size-11 fibers. This has also been checked by exact enumeration.

Contrast the [Fermat square-offset chart](https://github.com/eliottcassidy2000/math/blob/8605cb13f9dc25b5ea5984e33aa29d996a0e7e3f/research/fermat-orientation-uniform-square-root-offset-sieve.md). Write x=h−M and x²+b²=M²+1 with M=2^(2^(n−1)), n≥2. The right side is 2 at both primes 3 and 5, forcing x,b≡±1 at both. The derivative with respect to either coordinate is a unit. For each of the 2p² choices of x mod p³, exactly two b lift, one on each sign. There are 36 points modulo 27 and 100 modulo 125, hence 3600 via CRT; no singular fold. These calculations give neither a global positive Pollock representation nor a Fermat factorization or cutoff.
