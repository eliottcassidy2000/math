# Squarefree scales among primitive optimal hexagon profiles

The [primitive profile height census](https://github.com/eliottcassidy2000/math/blob/169bf04c236bbc9ef203acdff19aba50e11039c4/research/integer-optimal-hexagon-primitive-height-census.md) uses a named ratio r/s in [3/2,2], with gcd(r,s)=1, and primitive minimum bracket Q=rs/gcd(r,3). The [occupied-scale analysis at fixed prime count](https://github.com/eliottcassidy2000/math/blob/4b94ab4f1ee2c5665b31fbdfa689885b54f02b49/research/integer-hexagon-fixed-prime-count-core-dominance.md) instead counts each scale once. Here we put **no restriction on the number of prime factors**, insist that Q be squarefree, and count labelled primitive profiles, not distinct Q.

For Q<=X the answer is asymptotic to
```
(16/27) log(4/3) X * product_(ell prime, ell!=3)(1−3/ell²+2/ell³).
```
The constant is approximately 0.065994. Exactly half the main term has odd Q, and independently half has 3 dividing r. In particular this is not the one-third odd fraction in the unrestricted primitive-profile law.

## Local factors from the denominator price

The sector r/s in [3/2,2] with rs<=Y has area (Y/2)log(4/3). For any prime ell other than 3, squarefreeness and coprimality require both valuations to be in {0,1}, not both one. The residue density modulo ell² is
```
(1−1/ell)^2 + 2(1−1/ell)(1/ell−1/ell²) = 1−3/ell²+2/ell³.
```
At 3, if r is a unit, s has valuation at most one; density 16/27 and Y=X. If r is not a unit, s is a unit and r has valuation one or two; density 16/81 and Y=3X. The two area contributions at 3 therefore agree exactly. At 2, demanding Q odd replaces the local density 1/2 by 1/4 independently of the 3-mark. Multiplying the factors gives the result.

For rigor impose all the local tests through a fixed cutoff L, count residue classes in each dilated bounded sector by area plus O_L(sqrt(X)), and then let L increase. The coordinates in either sector are O(sqrt(X)). Pairs where an omitted prime divides both coordinates contribute O(X sum_(ell>L) ell^(-2)). An omitted square dividing one coordinate contributes the same bound: count multiples of ell² in that coordinate by O(sqrt(X)/ell²), then choose O(sqrt(X)) possibilities for the other. These estimates are uniform in X and make the omitted tail vanish after division by X. The product converges, with a simple O(1/L) absolute tail bound.

Checks for X=1,000; 10,000; 100,000; 1,000,000 gave respectively 72,646,6626,66382 squarefree profiles, of which 40,328,3308,33432 had odd Q. At X=1,000,000 exactly 33191 have the marked numerator divisible by 3; exact equality in that count also follows from the parity swap a -> 3/a, since for squarefree Q the two coprime reduced numerators in this pair have exactly one divisible by 3. In fact the same swap always toggles whether 3 divides the reduced numerator: if r is a 3-unit, the other numerator is 3s; if 3|r then the other numerator is s, a unit. The asymptotic does not assert an analogous density for occupied scales or actual equal-area tilings.
