# Exact odd-leg shared-bit carrier optimum

Complement the [even-leg reciprocal-divisor law](https://github.com/eliottcassidy2000/math/blob/cfec4ca6cf684a2753f27a280b9d969441340a49/research/littlewood-odd-clock-even-leg-optimum-reciprocal-divisor.md) by allowing only **odd long legs**. For ℓ=2k+1≥3 put a=ceil(k/2), w=ℓ−1−2a. Let g be the greatest degree ≤w of a monic self-reciprocal divisor of X^ℓ−1 over F₂; the divisor 1 is allowed, and unlike the even-leg case the factor X+1 is not mandatory. Then the sharp auxiliary order is
```
  2^(2(ℓ−g)+1).
```
This optimizes the one-shared-involution carrier, not the whole marked local model; the [unrestricted early triangular minima](https://github.com/eliottcassidy2000/math/blob/59dc21f5de45bc7f9f93c772bb7bb56844f6f796/research/shannon-triangular-depth-eight-nine-unrestricted-centralizer-proof.md) are a separate question.

## Polynomial constraint and its converse

The binary support on 2ℓ heights has polynomial f(X)=X G(X²), since every allowed index is odd. Its support is invariant under i↦2ℓ−i. Hence the support of G lies in [a,ℓ−1−a] and is symmetric around the integer (ℓ−1)/2. After stripping a monomial, G is reciprocal of even degree at most w. In characteristic two, f=X G(X)^2. Accordingly the kernel dimension of the full circulant is twice the degree of gcd(G,X^ℓ−1), and this gcd is reciprocal.

Conversely every candidate divisor D can be used. If its degree is even, center D itself in the allowed interval. If its degree is odd, it contains X+1: the other irreducibles come in even-degree reciprocal orbits. Use (X+1)D instead, then center it. This raises the width by one but still fits because w is even; it does not change the gcd since X^ℓ−1 is squarefree. The gcd degree is therefore exactly g for some support, and no support beats it. As usual, the binary rank supplies distinct cosets modulo the center, and the shared bit requires two central elements.

## Preserve the shift without a sign correction

Odd legs connect the parity shores rather than remaining within them. Start with involutive marked lifts in the binary carry group. The radical splits into the two coordinate shores, because the alternating form is block off-diagonal. Lift each shore's radical by products of the marks in that shore; all those marks commute, so the lift is a homomorphism from the binary vector space. Its image is central and projects injectively to the radical. The two lifts commute and meet trivially even modulo the common bit: their binary supports are on disjoint shores. The shift permutes the two subgroups, so killing their product preserves the shift and the bit. This attains the claimed order. In particular this bipartite case does not need the alternating-inverse repair used when [both parities of long leg are allowed](https://github.com/eliottcassidy2000/math/blob/13a634fe27a27f205e590d3666bfefcde1d3584f/research/littlewood-odd-clock-optimal-shared-commutator-carrier.md).

Examples: ℓ=3 gives 2⁷ (only the antipodal option), ℓ=9 gives 2¹³, and ℓ=15 gives 2¹⁹ by combining a reciprocal degree-two factor and a reciprocal degree-four factor. At ℓ=15 the even-only optimum is 2¹⁷ and allowing all long legs also gives 2¹⁷. When ℓ is prime and 2 is primitive modulo ℓ, the gcd has degree at most 1; this is achieved whenever w≥2 by the centered square (X+1)². Thus primitive cyclotomic factors provide no multileg saving on either parity.
