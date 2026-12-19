# Cube roots of the cubic different: separate the norm veto before applying the mean

This extends the two-mean density bound in the seminar, using Theorems 6 and 10 and the norm quotient in §7.1 of [Bhargava's preprint](https://hexagonmath.org/pdf/2612.03646v1). It is a deduction from those stated results, not a replay of their arithmetic orbit counts.

Fix a signature, a conductor f, and compatible local cubic algebras, including all primes dividing 6f, in a positive-density family with no additional discriminant congruences. Let t be the number of totally ramified primes, s the number with cyclic local cubic algebra, ν=3 for totally real and 1 for complex. Put h=|Cl(C)[3]|, and
```
A = 3^s + 3^t/(3ν),
G = product_p Z_p^× / N(O_(C,p)^×),   g=|G|.
```
These are constant family parameters (A is the mean h, not a pointwise claim). Call a field favorable if the class of the codifferent maps to 1 in the surjective norm quotient Cl(C)→G of (20). The different has a cube root exactly when the codifferent does.

Then the favorable set has density 1/g. On its complement the different is never a cube. On the favorable set the **lower limiting proportion** of cubes is at least
```
max(0, 1 - (A-g)/(3g)).
```
In the original family the lower limiting proportion is the preceding quantity divided by g, and the upper limiting proportion is at most 1/g.

## Proof

The quotient G has exponent dividing 3, since the norm of a rational unit is a cube. Thus all cubes map to its identity. Surjectivity also implies that g divides |Cl(C)/3Cl(C)|=h, since the quotient factors through Cl(C)/3Cl(C). The favorable condition is a fixed congruence condition after subdivision into the local-algebra charts: a local unit class of |disc(C)| Nδ_p is prescribed, with δ_p a chosen local generator of the codifferent. As in §14, the discriminant unit is uniform on its unit-square coset, independently across the fixed places. Squares still surject to the exponent-three quotient, so the fraction favorable is exactly 1/g.

Now restrict to its finitely many admissible favorable congruence classes. Theorem 6 preserves the first moment A of h under this restriction; Theorem 10 gives mean g for the number q of cube roots, since its local q0 is exactly g there. Pointwise q=h on successes and zero on failures. If a favorable field fails, its nonzero class in Cl(C)/3Cl(C) lies in the kernel of the surjection to G. Since this kernel is an elementary 3-group, its order is at least three. Therefore h>=3g in each favorable failure. Averaging h−q on the favorable set gives the result.

## Concrete tame case

If all totally ramified primes are tame, then g=3^s. Indeed a tame totally ramified cubic unit norm reduces to the cube map on the residue-field units; its principal-unit norm is onto, as cubing is an automorphism on rational principal units at p≠3. A partially ramified cubic algebra has a degree-one factor, and an unramified local norm is onto on units. At a tame ramified prime the norm index is three exactly in the cyclic case.

In particular, if all t=s totally ramified primes are tame and cyclic, the favorable conditional lower bound is 26/27 in the real signature and 8/9 in the complex signature, **independent of t**. The unconditional lower and upper bounds within that local family are
```
(26/27)·3^(-t) <= lower limiting proportion <= upper limiting proportion <= 3^(-t)   (real),
(8/9)·3^(-t) <= lower limiting proportion <= upper limiting proportion <= 3^(-t)       (complex).
```
With 7 the only totally ramified prime, this gives [26/81,1/3] in the real family and [8/27,1/3] in the complex family. The g=1 fundamental-discriminant case recovers the original two-mean bounds. The improvement for g>1 comes from using the same discriminant mark in both means before pricing failures; it does not assert a density limit or any new class-group average.

## An explicit residue mark at a tame cyclic prime

At a tame cyclic p fix the local algebra by a Kummer generator theta with theta^3=up for a unit u. Its Eisenstein power basis is integral, and a generator of the codifferent is 1/(3 theta²). Its norm is 1/(27 u²p²). Thus (20) says the favorable condition is precisely that |d|(f/p)²/u² be a cube in F_p^×, where the field discriminant is d f² (the factor 27 is itself a cube). For f=7 the three local Kummer unit classes u=1,2,3 select respectively d in ±1, ±3, ±2 modulo 7. Signs of d are immaterial since −1 is a cube. This specifies which third of the family can contain cube classes; it is stronger than just saying a third is eligible.
