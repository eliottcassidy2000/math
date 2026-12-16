# A joint Pell test after the shared ternary guard

The [length-30 exclusion](https://github.com/eliottcassidy2000/math/blob/d5617e26589a2694771330b2eb8ba3ec40f7690d/research/collatz-shared-seed-two-raw-square-joins-ternary-separation.md) stops at incompatible cylinders. Here is an exact next gate for a fixed pair of tapes once that obstruction is gone. It does not assert that a compatible pair exists at any particular horizon.

Fix k and combine the two ternary cylinders with the dyadic seed class. Along the resulting common integer ray B=B₀+Qu, the two raw sums have integer forms A u+C and B u+D; here A,B>0 are the respective increments (the symbol B in the two affine forms denotes the second increment, not the seed coordinate). Shorten the ray by a finite prefix to enforce positivity and both smaller-source inequalities. Rebase u if desired so that u≥0.

To ask for two exact squares x²=A u+C and y²=B u+D, eliminate u:
```
B x² − A y² = B C − A D.
```
Retain x²≡C mod A and x²≥C so that the parameter u=(x²−C)/A exists and is nonnegative. No independent choice of phases for the two roots is allowed.

Write AB=d f² for squarefree d. With X=B x and Y=f y, the equation is X²−dY²=B(BC−AD). The exact remaining guards are B|X, f|Y, and (X/B)²≡C mod A, with X²≥B² C. All congruences can be tested on the pair modulo lcm(AB,f). If d>1 and the right-hand side is nonzero, fix a positive integral norm-one Pell unit greater than one and enumerate the finitely many representatives with X+Y√d in [√|B(BC−AD)|, ε√|B(BC−AD)|). Each representative is bounded because its conjugate is the fixed norm divided by this bounded positive value. Multiplication by the unit permutes the residue-pair states at the stated modulus. Therefore a surviving residue phase yields unbounded positive solutions, as sufficiently large positive unit translates have X,Y>0 and clear the height guard. Conversely any genuine square pair supplies one of those surviving phases. For zero right-hand side and d>1 the only solution is zero, which is checked separately. For d=1 and nonzero right-hand side use the finite signed factor pairs of (X−Y)(X+Y). For d=1 and zero right-hand side the two linear factors are checked directly with the congruences and height guard.

This is stronger than testing two separate square progressions: compatible individual squares can still fail jointly. For example u and u+2 each take infinitely many square values for u≥0, but no two nonnegative squares differ by 2, since the difference of two squares cannot be 2 modulo 4. The retained object for the next search is the common conic with named root congruences, not two independent square-existence bits.