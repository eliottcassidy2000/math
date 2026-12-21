# Exact eventual finite-model order for the triangular clock

[Littlewood's mixed-word sieve](https://github.com/eliottcassidy2000/math/blob/805bb0ad17aeb7ca1c9ab23d7132d123061b1dbf/research/littlewood-triangular-local-model-exact-mixed-seam.md) found the same two parity formulas through relation depth 500. They hold for **all sufficiently large depths**. In the quotient search itself, the argument below starts at L=100, so the existing replay for 25≤L<100 closes that model for every L≥25. For arbitrary finite marked models keep the [fixed presentation threshold](https://github.com/eliottcassidy2000/math/blob/1c30b9cbfd748df955f61480d1f989291fa17fe0/research/triangular-halting-clock-sharp-local-finite-model-growth.md).

Let m be the dihedral period, h the least hexagonal norm of an Eisenstein ideal generator h+yζ, and set b=h−2y≥0 after reflection. Then the exact winners are:
```
even L: (m,h,b)=(L−5,L−4,2), order (3/2)(L−5)[3(L−4)^2+4];
odd L:  (m,h,b)=(L−3,L−6,3), order (3/2)(L−3)[3(L−6)^2+9].
```
Each gives precisely the two reflected y choices in the original parametrization. Both are genuinely off the balanced center.

## Reduce all viable optima to three scalar inequalities

The exact quotient search has L−5≤m≤L+1, L−6≤h≤L+1 and 0≤y≤h/2. First restrict to y≥8. A discarded y≤7 costs at least 6(L−5)(L−6)(L−13), greater than (9/2)L³ for L≥100, whereas the two displayed candidates are below (9/2)L³. They satisfy the short-test inequalities proved next, and their y is at least 8.

By the mixed-word theorem, only associates of h+yζ need testing. Up to joint sign they are (h,y), (y,y−h), and (y−h,−h). A pure triangular relation with ≥6 b letters costs at least 2ceil(h/2)+6, attained by the six-cycle, and no excursion with fewer than four b letters reaches a nonzero pure triangular translation in this range. On four b letters with dihedral target 0, the three a-letter costs are respectively 2h−2y, 4h−2y, and 2h+2y. Thus the pure triangular tests pass exactly when
```
h+(h mod 2)+6 > L,    h+b+4 > L.
```

For mixed words the target d can only be ±m and cannot have ≥6 b letters. Two b letters are possible only at m=h, from the middle associate, with length h+2. For four b letters use v=d−x+z and a-cost |x+v|+|z+v|+|v|. For the first associate the costs are 3m−2b (d=m) and 3m+2b (d=−m); both exceed L since b≤h−16. For the second and third associates with d=m the cost is exactly h+|m−h|: y≥8 makes the two large coefficients keep their signs. For d=−m both costs exceed L directly. Zero b letters cannot be mixed here. So the additional tests are exactly
```
h+|m−h|+4 > L,    and if m=h then h+2 > L.
```
The independent pure-dihedral condition is already m≥L−5. These inequalities apply to the candidate y as well, so exclude every missed low-offset optimum.

## Minimize the surviving polynomial

The order is (3/2)m(3h²+b²); for each h choose the smallest admissible m and b. For even L, h=L−6 fails the six-step pure test. At h=L−5, the least m is L−3 and the least b is 3. At h=L−4 they are L−5 and 2. Subtracting the second scaled order from the first, without the common factor 3/2, gives 2L+8>0. For h≥L−3, even the relaxation m=L−5,b=0 is larger than the claimed winner.

For odd L, h=L−6 gives least m=L−3 and b=3. At h=L−5 the least m is again L−3 and b=2, more expensive. At h=L−4 they are L−5 and 1, whose excess before the common factor is 6L²−56L+106>0. For h≥L−3 the lower bound with m=L−5,b=0 is greater even than that last candidate. This proves the minimum, including uniqueness up to the reflection y↔h−y.

This is an exact algebraic version of the [ternary repunit top-carry comparison](https://github.com/eliottcassidy2000/math/blob/1518d006df004ea002a0458b3633ba3694f14eda/research/shannon-ternary-repunit-exact-detection-and-presentation-gap.md), [rooted CRT phase alignment](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/precision-simplex-cycle-frieze-gluing.md), and [square-torus late winding](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/square-torus-shear-spectral-recovery-late-walks.md): an independent side optimum misses the jointly visible short relation. This does not give a finite-table halting reduction.
