# Prescribed prime precision determines the exact smallest nonzero Mondrian side gap

This extends the [affine aspect bank](https://github.com/eliottcassidy2000/math/blob/6864cb83be279dbe19a7e6c6f4cf1242a236c865/research/mondrian-24-aspect-exclusions-and-24-unit-seam.md) in the direction suggested by the [marked lowest-layer result](https://github.com/eliottcassidy2000/math/blob/2c19427d3b656a2df6f8338b4cb73e54410ec5d3/research/mondrian-square-ladder-exact-critical-layer-law.md). This is a theorem about one affine pattern at a time, not a probability statement about the square ladder.

Take any primitive-axis integer layout of distinct-width, equal-area tiles. Write its canvas sides gU,gV with gcd(U,V)=1. Scale the two axes by a,b positive integers. At finitely many primes p prescribe exact v_p(a)=alpha and v_p(b)=beta. Write A_p=v_p(U)+alpha, B_p=v_p(V)+beta, e_p=min(A_p,B_p). Then the **smallest positive absolute side gap among strict layouts** is

    g · product_p p^(e_p + [p=2 and A_p=B_p]).

Both signs attain the bound in infinitely many strict layouts. More generally a fixed nonzero determinant d=Ua−Vb is possible iff at every prescribed prime:

- A_p != B_p: v_p(d)=e_p;
- A_p = B_p, p odd: v_p(d)>=e_p;
- A_p = B_p, p=2: v_p(d)>=e_p+1.

The equality case at 2 is the only extra penalty. Fixing valuations of the multipliers alone would give the wrong criterion; compare the valuations of the two *weighted* sides.

## Exact density in each signed Bézout line

At a prime p with admissible d put L=max(alpha−v_p(V),beta−v_p(U),0). Of the p^(L+1) residue classes of the integer line parameter t, exactly p−1 are allowed, except when A_p=B_p and v_p(d)=e_p, in which case exactly p−2 are allowed. Thus the success density on the line is the product of these fractions. The finite list of forbidden stretch ratios does not change it.

Proof. The integer line has a=a0+Vt,b=b0+Ut because gcd(U,V)=1. Divisibility by p^alpha,p^beta is solvable exactly when p^e_p divides d: after substituting the divisible variables, the two coefficients generate the ideal p^e_p locally. When solvable the constraints define one class of t modulo p^L, from the homogeneous shifts. Write t=t0+p^L s. After dividing the substituted equation by p^e_p, at least one coefficient is a unit. If exactly one coefficient is a unit, that variable is fixed and nonzero mod p precisely when v_p(d)=e_p; the other variable runs through all p residues. If both coefficients are units, both variables run through all residues, with two forbidden zeros at distinct s if the right side is a unit, and at the same s if the right side is zero. This gives the displayed residue counts and explains why cancellation is compulsory in the equal-valuation binary case. CRT combines all chosen classes, and t large gives positive coordinates.

Along a line with d!=0 the ratios a/b never repeat: two parameter values would give a cross-product equal to d times their difference. Hence every individual forbidden ratio excludes at most one parameter, and deleting finite exceptions leaves infinitely many strict layouts and the same density. The product giving the smallest determinant meets every valuation condition and divides every admissible determinant. For exact first representatives, a forbidden reduced ratio r/s can remove a candidate only if Ur−Vs is nonzero and divides d, with positive multiplier d/(Ur−Vs). That provides a finite skip list without testing arbitrary scale pairs.

## The 24-tile canvas

Here g=24, U=672, V=275. Examples checked against the full width-pair bank:

- At 2, require a odd and v2(b)=5. Then the weighted sides meet at valuation 5, and the factor 2 from cancellation forces d=±64, gap 1536. Witnesses (537,1312) and (13,32).
- At 3, require 3∤a and v3(b)=1. The weighted sides meet at valuation 1, yet there is no extra ternary penalty: d=±3, gap 72. Witnesses (124,303) and (701,1713).
- Both conditions simultaneously force d=±192, gap 4608; (511,1248) and (1139,2784) work. At this minimum the t-density is (1/2)·(1/3)=1/6; for both primes L=0.
- At the new prime 13, requiring v13(a)=1 and 13∤b still gives gap 24: (1508,3685) and (2067,5051). No forbidden stretch can use 13.

The three transferred ideas are distinct: the [Paley signed read](https://github.com/eliottcassidy2000/abstract-structures/blob/main/tournament-frobenius-local-switches/projective-paley-quadratic-class-reads.md) retains the marked relation instead of just the marginal counts; the [frieze Ferrers layers](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/frieze-orientation-square-class-and-ferrers-color-layers.md) tag individual primes; the [Collatz–Petersen merger bank](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/collatz-thirty-wrap-merger-side-fixed-thirteen.md) distinguishes the named side at a shared threshold. Here the actual theorem is the one-versus-two forbidden zero classes and their CRT product, not a claim about those dynamics.
