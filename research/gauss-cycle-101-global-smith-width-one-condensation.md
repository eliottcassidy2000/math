# Global Smith determinant size and width-one condensation across the primes

Cycle 116/223 · 000101 (manifest title only; independent probability and arithmetic). Local Smith determinant valuation law from 096 and the finite giant result 098 admit a global counterpart.

Fix c≥1 and n≥1. At every prime independently sample a Haar n×(n+c) Z_p matrix with valuation S_p. Put D=∏_p p^{S_p}. This is almost surely finite: P(S_p>0)≤Σ_{j=1}^n p^{-(c+j)}≤p^{-(c+1)}/(1−p^(-1)), summable over p. For a>1 write Z_a for the positive-integer law P(Z_a=m)=m^(-a)/ζ(a). By the Euler product, its prime valuations are independent geometric variables with ratio p^(-a). The exact geometric decomposition of each S_p therefore gives
 D =_d Z_(c+1) Z_(c+2) ... Z_(c+n)
with independent named factors. This argument uses only absolute convergence of the elementary Euler product.

Consequently its Mellin transform is ∏_{j=1}^n ζ(c+j+s)/ζ(c+j), Re s>−c. Its probability at m is m^(-(c+1)) times the multiplicative divisor function Σ_{d_1...d_n=m}∏d_j^{-(j−1)}, divided by ∏ ζ(c+j). For n=2 the divisor function is σ_(-1)(m), the normalized aliquot-plus-unit weight.

## Global large-size theorem
Write B=∏_{j=2}^n Z_(c+j), B=1 if n=1. For real X≥2,
 P(D>X)=C_(n,c) X^(-c)+O_c(X^(-c−1)(1+log X)),
 C_(n,c)=[1/(c ζ(c+1))]∏_{j=2}^n ζ(j)/ζ(c+j).
The error is uniform over n, including n=∞. The conditional B-law given D>X converges in total variation to the *global width-one* law ∏_{j=2}^n Z_j, with error O_c((1+log X)/X), uniform in n. This is the global analogue of exact local giant Ferrers-row removal, by size-bias rather than a top-row identity. Moreover D/X conditional on D>X tends Pareto tail y^(-c), y≥1, independent of the limiting named B register (joint convergence in bounded tests of B and upper-tail events in D/X).

## Proof
The elementary integral comparison gives P(Z_(c+1)>z)=z^(-c)/(cζ(c+1))+O_c(z^(-c−1)) for z≥1. The B tail is O_c(z^(-c−1)), uniformly n: write B=Y W with Y=Z_(c+2), and W product of remaining laws; E W^(c+1)=∏_{j≥3} ζ(j−1)/ζ(c+j) is bounded by ∏_{k≥2}ζ(k)<∞, while Y's tail is O_c(z^(-c−1)) for all positive z (increase constant for z<1). Therefore E[B^(c+1);B≤X]=O_c(1+log X), and E[B^c;B>X]=O_c(X^(-1)), by summation/integration of that tail.

Compare the unnormalized conditional measure P(B=b)P(Z_(c+1)>X/b) with P(B=b)b^c X^(-c)/(cζ(c+1)). On b≤X their total absolute difference is O_c(X^(-c−1) E[B^(c+1);B≤X]); on b>X both totals are O_c(X^(-c−1)). Summing proves the tail formula because E B^c=∏_{j=2}^n ζ(j)/ζ(c+j). Normalizing the two measures gives the TV bound, since C_(n,c)≥1/(cζ(c+1)) uniformly. The tilted named factors stay independent and have exponent (c+j)−c=j, giving the width-one law. The joint assertion follows by repeating for yX, dividing by P(D>X) and holding fixed y≥1. Infinite n justified by the summable probabilities of any nonunit factor.

At infinite rank C_(∞,c)=∏_{j=2}^{c}ζ(j)/c by telescoping. In particular width one has exact leading tail constant 1, width two ζ(2)/2, width three ζ(2)ζ(3)/3. Width zero is genuinely different: P(S_p>0)≥1/p and the independent prime series diverges, so infinitely many nonunit local factors almost surely. No finite global determinant-size random integer exists in that undeformed model.

Three historical roots:
- [k-nacci tower Euler-product universality](https://github.com/eliottcassidy2000/math/commit/981b670f2752d6ba73109b677ae0c3ee527fa818)
- [aliquot inverse fibers and weighted complements](https://github.com/eliottcassidy2000/math/commit/80dd70de5d03a192bddedbd0f8adb779616d11db)
- [zeta residue synthesis](https://github.com/eliottcassidy2000/math/commit/b2e05dd9f302d3b9dd51092051084b27c9f01482)
Peer Shannon's exact common-register conditional independence motivates using named factors rather than anonymous determinant totals. This is a precise global product law for independently sampled local matrices, not proof of an arithmetic global section or absolute shtuka.
