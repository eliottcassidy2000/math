# Optimal local separation of the regular flags

The [six-rational-flag obstruction](https://github.com/eliottcassidy2000/numerology/blob/3d729c851eef90768d35ff934fcae338e1c0e354/papers/beal-order-three-equation-ledger.md) concerns the field of definition. Separately, the [two stable boundary diagrams in Beal's hexagon](https://github.com/eliottcassidy2000/math/blob/9fdd8d043a789a6e9cb27113a5a78e110d3c296f/research/beal-six-flag-modular-j-integral-reduction.md) concern how many distinct targets an integral place lets one see. Here is the sharp one-chart count for *every* regular n-gon. It holds even if one is allowed to choose the projective change over an algebraic extension of Q_p.

Write n=m p^a with p prime and gcd(m,p)=1, and let R_p(n) be the maximum number of distinct reduced images of the roots of unity μ_n in any one projective coordinate. Then
```
a=0:                  R_p(n)=n
a=1 and m=1:          R_p(n)=p
a≥2 and m=1:          R_p(n)=p+1
a≥1 and m≥2:          R_p(n)=max(m,p+1).
```
Thus a regular prime-gon can be completely separated at all primes, including its bad-looking own characteristic after a scaling. A composite n-gon at a prime dividing n cannot be completely separated by *any* projective chart. For the Beal hexagon specifically the numbers are 3 at 2, 4 at 3, and 6 at every larger prime. This distinguishes potential good reduction of the flag set from rationality, degree of the cover, and the size of its reduction symmetry group.

## Count in one ball

Work over a finite local field containing the flags and the chosen chart, enlarging it when necessary. An integral projective map can send the image of infinity under the chart to infinity exactly: choose a primitive vector on that image and complete it to an integral basis. This postcomposition preserves the number of reduced images; the resulting map is affine, of the form (z−A)/B. Its finite reductions are the children at radius |B| of the closed ball |z−A|≤|B|. All outside points reduce to the *single* additional point infinity. If the ball has a flag, use that flag as its center (an integral translation of the affine chart), then multiply by its inverse, which permutes all the roots. So for counting it suffices to consider balls about the root 1.

If a=0, all differences of distinct roots are units, so the original chart already separates them. When a>0, at unit radius the reduced roots give the m distinct prime-to-p phases. At smaller radius the ball lies in one such group. Write its roots as a base phase times ζ_(p^a)^i. If their quotient has order p^s, the difference has normalized valuation 1/[p^(s−1)(p−1)]: the primitive p^s roots are conjugate and the product of their differences from 1 is Φ_(p^s)(1)=p. Consequently successive critical radii within a phase split the current ball into exactly p children, the next base-p digit of i; between critical radii its finite residue count is one. Each splitting has an outside class unless the ball contains the entire polygon. This is impossible at every smaller radius when m≥2, and for a pure p-power it happens only at the first split. If a≥2 there is a later split with an outside class. These are all possible radii, every critical radius is attained in the splitting field, and the displayed maximum follows.

The same argument gives a precise cluster recipe: first separate the m phases, then at each critical radius expose one exponent digit in base p. This is the simultaneous marked read, not a prime-size heuristic.

## The two sharp Beal charts are already rational

Use the [rational flag list](https://github.com/eliottcassidy2000/math/blob/9fdd8d043a789a6e9cb27113a5a78e110d3c296f/research/beal-six-flag-modular-j-integral-reduction.md) t∈{0,∞,±1,±3}. At 2, plain t realizes the maximum three reductions in P¹(F₂). At 3, scale to t/3: the flags {0,±3} become three distinct finite classes 0,±1 and the other triangle goes to infinity. It realizes four, and no algebraic base extension can do better in one chart. At 5 six flags fill P¹(F₅) exactly, which explains why agreement in the count at good primes need not imply agreement in symmetry (compare the [exceptional good-prime calculation](https://github.com/eliottcassidy2000/math/blob/462dae980b3e23e2ad716437d68dbe6fb1fd1afd/research/beal-six-flag-exceptional-good-prime-symmetry.md)). Nothing here rechecks the spectral-height inequality.
