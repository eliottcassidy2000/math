# Completing the two line parameters raises the exact Pollock bank to exponent 35/24

In the same prime-offset bank as [Cauchy](cauchy_pollock_off_resonance_prime_height_bank_20261211.md), for every fixed 0<δ<1/16 there are Y^(4/3+2δ−o(1)) distinct actual targets with five distinct positive indices and primitive offsets, of diameter O(Y^(2/3+δ/2)). In particular the exponent approaches **35/24**, and one may use diameter O(Y^(67/96)). This improves on the collision-limited exponent 10/7 of [Lagrange's coprime-line annulus](lagrange_pollock_unimodular_annulus_bank_20261211.md), whose incidence lower bound works through δ<1/15. It does not fill the Y^(5/3) bank.

The new point is to complete **both** q and q' at once for distinct heights. The original proof bounded the number of q' roots with q fixed and did not exploit that both variables lie in intervals of length X, while a typical modulus has size XJ.

## The binary cubic at a possible collision

Use X=Y^(1/3+δ), J=Y^(3δ) and the line m=(B(a,h,q)−aD)/h, with the same fixed progressions and prime h∼J. Write z=q+5a. By direct expansion the intercept satisfies

    3B(a,h,q) = z³−z−5a³+5a−3ah.

For distinct primes h,h', let d=|h'a−ha'|>0. A collision at integer height requires h B(a',h',q')≡h' B(a,h,q) mod d. Thus (z,z') must satisfy

    h(z'³−z') − h'(z³−z) + C = 0 mod d,

where C depends only on the already fixed a,a',h,h'. Both intervals for z,z' have length O(X). It is harmless here to drop the fixed residue classes and the further real restriction on the height. The primes h,h' are coprime to d because the two original line slopes are in lowest terms.

Let e be the product of the distinct primes dividing d but not B₀=6hh'(h'²−h²), so e is squarefree; discarding other constraints gives an upper bound. For every p|e, the plane cubic over F_p is absolutely irreducible. A reducible cubic would have a line factor over the algebraic closure. A vertical line is impossible; substituting z'=αz+β forces β=0 from the quadratic term and both α³=h'/h and α=h'/h from the cubic and linear terms. That would require h'²≡h² mod p, which is excluded. This argument is uniform in C.

## Complete the two intervals

At any nonzero frequency over F_p the cubic's exponential sum is O(√p) by [Bombieri's curve estimate](https://www.mathnet.ru/php/archive.phtml?jrnid=mat&option_lang=eng&paperid=462&wshow=paper). To check its hypotheses, the projective cubic meets infinity in three distinct smooth points over the algebraic closure (the leading equation is h z'³=h' z³, p≥5). A nonzero linear form has a simple pole at at least one of them, so is not of Artin–Schreier form on the normalization. The genus is at most one, the pole divisor has bounded degree, and passing between the affine curve and its normalization adds only O(1) terms. At zero frequency the trivial bound 3p suffices.

CRT gives a completed coefficient at (v,w) of size at most e^(1/2+o(1)) sqrt(gcd(v,w,e)). For intervals of length O(X), their normalized transforms have zero coefficients O(X/e) and nonzero L¹ mass O(log(2e)/c) on multiples of c|e. Separating the zero pair, the two axes and the rest, the count for fixed a,a',h,h' is therefore

    e^o(1) [ X²/e + √e + X/√e ].

Indeed the sum over common divisors on the nonzero pair is bounded by Σ_{c|e} c^(1/2)c^(−2); on an axis it costs at most Σ_{c|e} c^(−1/2)=e^o(1). The estimate also holds for e=1 by direct counting.

## Sum the squarefree loss, including unequal heights

Put D₀=O(XJ). For fixed h,h' one has, uniformly,

    Σ_(1≤d≤D₀) 1/e(d) = Y^o(1).

For any fixed ε>0, apply Rankin with d^(−ε). At a prime outside B₀ the local Dirichlet-series factor is 1+1/[p(p^ε−1)], and the full product converges. At one of the discarded primes the factor is (1−p^(−ε))^(−1). Their product is Y^o(1) uniformly because B₀≤Y^O(1): split the primes at a large fixed threshold, and bound the contribution per remaining prime by any prescribed small multiple of log p. Finally D₀^ε is an arbitrarily small power. This estimate retains all high prime powers; it does not assume random determinants or a squarefree sieve.

The original linear determinant count gives O(X/J) pairs a,a' for a fixed d,h,h': both step sizes in that linear relation are ∼J. The three sums over d in the completed bound are at most

    X² Y^o(1),    D₀^(3/2),    X D₀^(1/2) Y^o(1),

using Cauchy–Schwarz on Σ e(d)^(−1/2). Include the O(J²) ordered unequal height pairs. Their total collisions are bounded by

    Y^o(1) [ X³J + (XJ)^(5/2) + X^(5/2) J^(3/2) ].

The last term is smaller than (XJ)^(5/2). At equal heights keep Cauchy's monic-cubic average with d=|a−a'|: it costs X³J Y^o(1) over all those pairs, and distinct parallel lines do not intersect. Thus the overall collision exponent is at most the larger of 1+6δ and 5/6+10δ. Both are smaller than the incidence exponent 4/3+2δ whenever δ<1/16 (the first inequality only needs δ<1/12).

Subtract pair collisions from the coprime-line annular incidence lower bound. The original bank separation excludes coincidences across different m; on one line norms already count distinct targets up to the standard subpower representation bound. This proves the claimed improvement with the same CRT and positivity requirements.

As a finite diagnostic, I checked all nonzero-frequency sums for y³−y−λ(x³−x)+C=0 at p=5,7,11,13,17,19, with λ≠0,±1 and all C. The 798 curves had maximum observed magnitude about 3.212√p. The proof uses the curve bound and the uniform squarefree-loss sum, not this diagnostic.
