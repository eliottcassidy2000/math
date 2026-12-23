# Exact local summand thresholds of the five Platonic number families

Cycle 22/223, 000007 (verification/implementation topic excluded); this is independent number theory, extending the archived 3-adic Pollock calculations.

Use T=n(n+1)(n+2)/6, C=n^3, O=(2n^3+n)/3, I=n(5n^2-5n+2)/2, D=n(9n^2-9n+2)/2. The least fixed number of terms sufficient modulo EVERY power of a given prime is exactly:

| family | p=2 | p=3 | p=5 | p=7 | p>=11 |
|---|---:|---:|---:|---:|---:|
| T | 1 | 1 | 2 | 2 | 2 |
| C | 2 | 4 | 2 | 3 | 2 |
| O | 1 | 1 | 2 | 2 | 2 |
| I | 1 | 2 | 1 | 2 | 2 |
| D | 1 | 1 | 2 | 2 | 2 |

Consequently modulo every positive integer (not simultaneously as an exact integer equality), the sharp budgets are 2,4,2,2,2 respectively, even when summands must be positive and pairwise distinct.

## Noncube cubic lemma
For p>=5 and a!=0, image size of f(x)=x^3-ax is (2p+chi(-3))/3. Every attained value has at least one simple preimage. Indeed ordered distinct collisions obey x^2+xy+y^2=a. This smooth norm conic has p-chi(-3) points (split product yields p-1; nonsplit norm yields p+1). Subtract the number r of diagonal solutions 3x²=a. If N_j counts output fibers of size j, N_2=r: a repeated root c has the other root -2c, distinct and simple, and the two critical values if present are distinct. So p=N_1+2N_2+3N_3 and p-chi(-3)-r=2N_2+6N_3. The stated size follows. Any singleton or triple fiber has a simple root as well.

The image size exceeds p/2, so V and z-V intersect for every z; the two-term representation lifts to every p-power by a simple-root Hensel lift. One term does not cover mod p. Completing the cube by translating n makes T,O,I,D nonzero scalar multiples plus constants of x³-ax with a nonzero mod p; for I at p=5 its leading coefficient disappears and I≡n, derivative unit, giving one term instead. For the others coefficients are units at all p>=5. This proves their large-prime rows.

At p=2 all four noncube families have a bijective branch: T(2u+1)=(2u+1)(u+1)(2u+3)/3, O(n)=(2n³+n)/3, I(2u+1)=(2u+1)(10u²+5u+1), D(2u+1)=(2u+1)(18u²+9u+1). Each is affine mod2 with derivative 1, so every residue lifts. At p=3, T(3u)=u(3u+1)(3u+2)/2, O(3u)=18u³+u, D(n)≡n, all affine mod3 with unit derivative. I misses 2 mod3; 0 and 1 are simple values via n=0,1, hence two terms lift all residues.

## Cubes
At p=2 the unit cube map is bijective (odd roots lift since derivative odd); represent every even residue as 1 plus an odd cube, odds as one cube plus zero. Mod4 rules out one. At p=3 unit cubes are exactly residues congruent to +/-1 mod9: use (1+3u)^3=1+9(u+3u²+3u³), an affine unit-derivative polynomial mod3 inside the parentheses. Mod9 cubes 0,+/-1 require four terms; every residue can be represented by four with a nonzero cube, and can lift by varying that cube within its mod9 class. At p=7 cubes are 0,+/-1, require three mod7, all targets have one nonzero selected term (zero as 1-1), and lift. At p>=5 with p≡2 mod3 cube map is bijective mod p; two terms lift every target including zero by 1-1.

For p≡1 mod3, p>=13, let chi be a nontrivial cubic character with chi(0)=0. For z!=0 count solutions x³+y³=z by summing (1+chi(a)+chi(a)^2)(1+chi(z-a)+chi(z-a)^2). The individual nontrivial character sums vanish; the four product sums reduce by scaling to Jacobi sums, two of absolute value sqrt(p) and two of absolute value 1. These elementary norms follow from J(alpha,beta)=G(alpha)G(beta)/G(alpha beta) when alpha beta nontrivial, |G(nontrivial)|=sqrt(p) by additive orthogonality, and J(alpha,alpha^-1)=-alpha(-1) by substitution a/(1-a). Thus at least p-2 sqrt(p)-2>0 solutions. A nonzero target has a nonzero summand; for zero use 1-1. Lift. One term cannot cover all powers of any prime because p has valuation 1 and is not a cube modulo p² (for p≠3 that already suffices).

Finally CRT combines the same number of summands across prime powers, padding with n=0 if necessary. Integer-valued polynomials above have period dividing 6 times the modulus, so taking arbitrarily large separated positive representatives preserves residues and yields distinct positive solid numbers. Sharp global modular lower bounds follow from the local obstructions. This does NOT establish the corresponding positive exact additive Pollock conjectures: the congruent representatives may be much too large.

## Archive joins
- [Solid-number record factors as elliptic traces](https://github.com/eliottcassidy2000/math/commit/49c7440e4296b5ba5b8bf764a279db4bdd507e42): exact density of four cubic sums versus the simpler image-size mechanism for two.
- [Seven-octahedral dyadic families](https://github.com/eliottcassidy2000/math/commit/301a9c338da708ffe94e5fd59faed12d09887bfc): the unresolved exact positivity/height gap remains after local coverage.
- [October centered quadratic integer grids](https://github.com/eliottcassidy2000/math/commit/a29feb4ac6e6337f7ad87ccbd93c892b10630fef): split/nonsplit norm conics over odd primes are the relevant two-dimensional arithmetic geometry.
- Peer offset LCM average-vs-worst difference: exact local existence across all primes does not pay the global height budget, just as an average denominator does not certify the worst one.
