# A reciprocity obstruction covering one third of integer sunrise parameters

Use the [twisted norm chart](https://github.com/eliottcassidy2000/math/blob/b24804ec9233cbb6b90a9858120bc93c55ec9d59/05-knowledge/results/kaczynski_crt_palette_eventual_period_and_twisted_sunrise_norms_20261212.md), with T=d·e and S=dX,V=eY. This gives two infinite exclusions without factoring T or checking the rank:

1. No T≡0 mod 4 has a positive rational lift.
2. If T is odd, write T−1=2^t M with M odd. No lift exists when t is even and M≡3 mod 4. These are the disjoint progressions T=1+4^j(4m+3) with j≥1.

Thus the excluded positive integer parameters have lower density at least 1/3: the first class has density 1/4 and the second has density Σ_(j≥1) 1/(4·4^j)=1/12. The claims only concern integral T>9; the real positive oval exists for every such T.

## Proof in the same marked frame

For even T one can choose d odd, by swapping the reciprocal orientation if needed. In fact the primitive triple cannot have all entries odd (then S,V,L all odd). At 2 its valuation pattern must be (0,0,a) or (0,a,a) up to order, by the integer slot theorem. In the first pattern V is odd, so e is odd; in the second pattern S is odd, so d is odd. For odd T, both orientations already have d odd.

For any such odd divisor d|T with a lift, every odd prime dividing T−1 splits in the norm character (−d/·), and hence the Jacobi symbol (−d/M) equals 1, where M is the odd part of T−1. Since 2^t M≡−1 mod d, quadratic reciprocity gives
```
 (−d/M) = (−1)^((M−1)/2 + ((d−1)/2)((M+1)/2)) · (2/d)^t.
```
This identity also holds for d=1 or M=1 with the usual convention. If M≡3 mod 4 the sign is −1 independently of d. For even t it cannot be canceled, proving both exclusions: in case 1, t=0 and M=T−1≡3 mod 4; in case 2, t is positive even.

The same calculation gives exact orientation-independent necessary filters in the remaining cases:
```
 M≡3 mod 4, t odd: (2/d)=(2/e)=−1              (T odd).
 M≡1 mod 4:        (−1/d)(2/d)^t=+1             (odd orientation d).
```
In particular in the first of these cases an odd T must have at least two distinct primes to odd exponent at which 2 is nonsquare, since squarefree prime support cannot occur in both d and e of a single split. This is a global reciprocity consequence of the common orientation, not a new sufficient local criterion or a classification of composite fibers.
