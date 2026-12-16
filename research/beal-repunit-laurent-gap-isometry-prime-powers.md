# The Beal preprint’s repunit gap is a general p-adic isometry

In §8 of the [Beal preprint](https://github.com/openai/math/blob/main/preprints/Beals-conjecture-and-primes-of-order-three-December-14-2026/paper.pdf), the length-13 cube-root approximation has denominator 243, and its nearest upper integer is just 1/243 away exactly for x≡57 mod 81. These are not accidental residues. They are the case (q,m)=(3,4) of the following prime-power mechanism.

**General statement.** Let q=p^r≥2, m≥1 and c_j=(1/q)_j/j!. Put F_m(x)=Σ_{j=0}^m c_j x^(m−j), E=rm+v_p(m!), δ=r+v_p(m), and D=p^E. Writing
`g_m(x)=(D F_m(x)−D c_m)/p^δ`,
we have g_m in Z[x], and v_p(g_m(x)−g_m(y))=v_p(x−y) for x,y∈Z_p. Thus the numerator b(x)=D(ceil(F_m(x))−F_m(x)) takes exactly the D/p^δ positive representatives of its fixed residue modulo p^δ, each on **one** x-class modulo p^(E−δ). No value is zero.

**Proof.** In c_j=Π_{i=0}^{j−1}(1+qi)/(q^j j!), the numerator is a p-unit, giving v_p(c_j)=−rj−v_p(j!). At each prime ℓ≠p the coefficients are integral since c_j is, up to sign, binom(−1/q,j), a continuous polynomial in its upper argument and a limit of integer binomial coefficients on ℤ_ℓ. Hence c_j has no denominator primes other than p. The coefficient of x in D F_m has exact valuation δ, while every coefficient of x² or above has strictly larger valuation: the successive denominator exponent decreases by r+v_p(j) at j→j−1. Therefore g_m(x) is a unit multiple of x plus p times an integral polynomial and no constant term. Subtract its values and factor x−y; the remaining factor is a unit. The map permutes every finite p-adic quotient. D c_m is a unit, so the residue for b cannot be zero mod p.

**The exact nonpower test.** For integer x≥2,
`F_m(x) < N_(qm+1)(x)^(1/q) < F_m(x) + c_(m+1)/(x−1)`.
The lower bound follows by taking qth powers: multiplying the truncated positive series gives coefficients bounded by those of the full geometric series through degree qm, with a strict inequality at degree qm−m−1. For the upper bound, the repunit is smaller than x^(qm)/(1−1/x), and the omitted coefficients c_j decrease. Thus N cannot be a qth power if b(x)(x−1)>D c_(m+1). In particular, all potential x are covered by explicitly identified p-adic cylinders truncated by this real height inequality; using just the smallest b gives a simple universal cutoff for each fixed length. This is a fixed-signature gap tool, not a substitute for the paper’s argument that 3-fullness forces an actual cube at length 13.

**Why 243, 81, 57 and 91 occur.** For q=3,m=4, E=4+v₃(24)=5 and δ=1+v₃(4)=1. Then D=243, the residue clock is 81, and
`D F_4(x)=243x⁴+81x³+54x²+42x+35`.
The possible numerator gaps are exactly b≡1 mod 3. The smallest b=1 solves g_4(x)≡−12 mod 81, uniquely x≡57 mod 81. Also D c_5=91/3. Every b≥4 clears the real gap bound when x≥9; b=1 does so because the smallest allowable positive x is already 57. The seven x from 2 to 8 have b values 232,82,67,187,199,103,142, again clearing 3b(x−1)>91. The numbers 243,81 are forced by the leading valuations, 57 is the unique digit string for this gap, and 91 is the numerator of the first omitted coefficient after the same normalization.

**Archive transfer.** This is the exact same “unit linear term, all other directions one digit deeper” mechanism as the [Pell exponent clock](https://github.com/eliottcassidy2000/math/blob/5b089f778bb2c8ed9cb4c24f68b60a4c141bc993/research/collatz-sharp-square-join-every-rung-dyadic-isometry.md). The unit digit reads a specific nearest-boundary residue; boundedness of actual height is a separate test in both cases.
