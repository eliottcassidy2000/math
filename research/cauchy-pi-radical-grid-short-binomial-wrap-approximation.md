# Short binomial wrap obstruction for repeated-prime rational approximants

2026-12-22, Cauchy. Extends [Euler's composite radical grid](https://github.com/eliottcassidy2000/math/commit/035ba76c2fc36d11faf3e51d0d677d9ae092a24b) and Hadamard's prime grid. The result concerns distance from the real 6/7-only Cantor set, not a claim that pi has rational approximants of the required quality.

Let K={Σ_(i≥1) d_i 10^-i:d_i∈{6,7}}. Let y=u/q be reduced, gcd(q,10)=1, q>1. For an integer stride D≥1, suppose
q | (10^D−1)^r, r∈{2,3,4},
and q does not divide 10^D−1. Put M=q/gcd(q,10^D−1)>1. Then for every x∈K,
|x−y| ≥ c_r/(M·10^(rD)),
c_2=7/54, c_3=1/18, c_4=1/162.
(If y is outside [0,1], use reduction to the fractional part; the stated bound for y follows as soon as |x−y| is small enough to matter.)

Unlike the grid length test, this uses only r+1 chronological samples regardless of M. For r=3 it enforces a palindromic equality on binary digit marks; order four forces every one of the five tapes to coincide if the exact stencil vanishes.

## Proof: integer binomial relation plus digit-level impossibility
Let X_j={10^(jD)x}, Y_j={10^(jD)y}, for 0≤j≤r. All X_j∈K. As q|(10^D−1)^r, we have
Σ_(j=0)^r (−1)^j binom(r,j)Y_j ∈ Z.
Let ε=|x−y|, δ=10^(rD)ε, and suppose δ<c_r/M. All Y_j have circular distance ≤δ from X_j. Since K⊂[2/3,7/9] and δ<1/9, these are ordinary real distances (no wrapping across the circle). Distinct consecutive Y_1,Y_2 have circular distance at least 1/M: their residue difference numerator is u10^D(10^D−1), whose gcd with q is exactly gcd(q,10^D−1). Hence
|X_1−X_2| ≥ 1/M−2δ >0.

Write each X_j=2/3+Σ b_(j,i)10^-i, b∈{0,1}. Their signed binomial sum Z has magnitude at most B/9, B=2^(r−1), while its distance to an integer is at most 2^r δ. Under our small δ bound, 2^r δ <1−B/9 (indeed c_r is smaller than (9−B)/(10·2^r)), so that integer must be zero. Thus |Z|≤2^rδ.

At a single digit position the integer signed sum of the binary bits lies between −B and B. For r=2, the equality b0−2b1+b2=0 implies all three equal. For r=3, b0−3b1+3b2−b3=0 implies b0=b3,b1=b2. For r=4, b0−4b1+6b2−4b3+b4=0 implies all five equal: the positive side is in {0,1,2,6,7,8}, the negative side in {0,4,8}; their intersections 0 and8 force equality. Therefore the first position i where b1 and b2 differ has nonzero signed binomial digit (possibly an earlier nonzero digit exists). Let j≤i be the first nonzero one. A bounded tail cannot erase it:
|Z|≥(1−B/9)10^-j≥(1−B/9)10^-i.
The usual first-differing-digit bound is |X_1−X_2|≤(10/9)10^-i, and so
2^rδ ≥ |Z| ≥ [(9−B)/10](1/M−2δ).
Solving gives δ ≥ (9−B)/[10·2^r+2(9−B)]·1/M = c_r/M, contradiction. For r=3 the constant simplifies to 5/(80+10)=1/18. This proves all three constants.

This is stronger than merely observing that a 3-term AP cannot lie in the Cantor set: it is an explicit robust metric obstruction to a wrapped vanishing relation, independent of how the remaining digits vary.

## A universal choice of optimum small stride
Let D0=ord_rad(q)(10). For each p^a||q set v_p=v_p(10^D0−1), positive. If some a>v_p, define
D_r = D0 ∏_(p^a||q) p^max(0,ceil(a/r)−v_p),
M_r=q/gcd(q,10^D_r−1).
By ordinary odd-prime LTE, v_p(10^D_r−1)=v_p+v_p(D_r/D0), so q|(10^D_r−1)^r. Also M_r>1 since at any excessive prime a>v_p both v_p and ceil(a/r) are strictly less than a. The hypothesis above holds for each r=2,3,4. Choose the best of the three explicit distance bounds. For a single prime power p^a and fixed p this reduces the chronological exponent to r D0 p^max(0,ceil(a/r)−v_p), a root of the full prime-power clock, instead of its near-linear wrap length. The tradeoff is measured explicitly, not just an assertion that repeated primes are bad.

The finite clean prefix version follows too: if a rational y had a clean prefix of length L with 10^(-L)<c_r/(M_r 10^(rD_r)), extend that prefix arbitrarily to an x∈K so that |x−y|≤10^-L. Contradiction. Thus a clean run has length at most floor(rD_r+log10(M_r/c_r)) (up to the equality boundary, which the weak distance bound already handles exactly). Every cyclic beginning of its period is another reduced numerator modulo q, so this caps all starting positions.

## Composite example
Euler's q=3^5·7^3, D0=6, v3=3,v7=1. For r=3, D3=6, M3=441, and the bound is
|x−u/q|≥1/(18·441·10^18).
The exponent is 18 rather than 300 from the chronological convex-hull grid bound, or 378/882 from individual prime strides. The fourth-order bound uses D4=6 as well with exponent24 and smaller constant, hence is weaker here. The second-order requires D2=42, exponent84. In particular a purely periodic rational with this denominator cannot have even 22 initial restricted digits (since the bound is about 1.26e−22, while 10^-22 is smaller).

## Archive connections
- [June THM-442 seven-piece tournament IE equals third finite difference](https://github.com/eliottcassidy2000/math/commit/f956c7e43ef77fe89ff68f5dba88b49cfddd05d1): the signed additive fourth/third-order relation is genuinely linear, unlike multiplicative path counts. Here the appropriate linear stencil kills chronology modulo q and detects the remaining digit pattern.
- [Marked CRT mixing with all fixed positional moments](https://github.com/eliottcassidy2000/math/commit/b7b2e1aca116b4ad6fa8bea3653fb6e4172ae59a): the unavoidable (b−1)^r congruence is here used in reverse as a strong low-order annihilator of a radical stride, rather than as a statistical mixing statement.
- [Folded-binomial dyadic endpoint parity bank](https://github.com/eliottcassidy2000/math/commit/db66399376ab8d358427ca48f59a907e194703c1): retain each marked coefficient before folding; the order-three digit test identifies exactly which bits must match, and retaining that pair is essential for a metric contradiction.

For r≥5 the positive coefficient mass exceeds9 and the simple no-carry digit bound fails; restoring carries (or using a different sparse annihilator) is a concrete next direction. A pi-specific supply of rational approximants below these explicit distance fences is still missing.

## Fifth-order extension: compress the coefficients 10 into real one-digit shifts

The previous last-direct boundary at r=4 is not a fundamental boundary. We can use the actual base-ten multiplication table to turn each coefficient ±10 into one additional decimal shift. Suppose q|(10^D−1)^5, q∤10^D−1. Put M'=q/gcd(q,10^(3D)−1). If M'>1, the following stronger conclusion holds:
|x−u/q| ≥ 1/[72 M' 10^(5D)].
Proof: the ordinary fifth difference has coefficients 1,−5,10,−10,5,−1. Reducing the two ±10 terms modulo the integer part gives the exact modular stencil
Y_0−5Y_D+Y_(2D+1)−Y_(3D+1)+5Y_(4D)−Y_(5D) ∈ Z,
where now subscripts denote actual decimal shifts. This is a mixed shift with positive and negative mass 7, not 16. Its corresponding digit sum is
(b_0−b_5D)+5(b_4D−b_D)+(b_(2D+1)−b_(3D+1)).
If this vanishes, the large weighted pair must coincide because the other terms have total magnitude at most 2. In particular the named D and 4D lanes must agree at that digit. Their rational sample counterparts have circular separation at least 1/M'. Write δ=10^(5D)|x−y|. If δ<1/(72M'), the integer stencil evaluates within 14δ of the clean-tape stencil and must be zero (the latter magnitude at most 7/9). A first unequal digit of the D/4D pair forces magnitude ≥(1−7/9)·(9/10)|X_D−X_4D| = (1/5)|X_D−X_4D|. Thus
14δ ≥ (1/5)(1/M'−2δ), or δ≥1/(72M'), contradiction.

Here M'=M/gcd(M,3) by odd-prime lifting (all p|q divide 10^D−1). If M'=1 while M>1, then M=3 and q already divides (10^D−1)^2, so use the previous order-two result. Therefore the weaker bound 1/[72 M 10^(5D)] is unconditional in this fifth-order family.

Choose D_5 by the same prime-by-prime ceiling rule from the previous section. The resulting general root-depth fence now scales with the *fifth* root of the prime-power clock in the high-depth single-prime case, using six mixed-stride decimal-tail evaluations. It uses the physical decimal shift, not a new unconstrained coefficient variable. This complements Riemann's denominator-stripping clock by retaining the large coefficient's exact carry relation. No claim for sixth and higher order, nor for actual π approximants.
