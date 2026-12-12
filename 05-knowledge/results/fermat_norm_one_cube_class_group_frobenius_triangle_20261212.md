# Norm-one cubes: the ideal-class gate and the Frobenius triangle

**Proved**, December 12, 2026. Imaginary quadratic norm-one tori only; not a statement about lifting Sunrise triples, elliptic multiplication, or analytic absolute shtukas.

## The missing gate beyond primewise valuation divisibility

Let K be imaginary quadratic, T(Q)={w in K*: w times conjugate(w)=1}, U=O_K* (all its elements have norm one), and W={w in T(Q): div(w) is divisible by 3}. There is a short exact sequence

    1 -> U/U^3 -> W/T(Q)^3 -> Cl(K)[3] -> 1.

The last map takes w to the ideal class of div(w)/3. Norm one forces the divisor to be anti-invariant: inert and ramified primes have coefficient zero, and split coefficients are opposite. If the divided divisor is principal, say div(u), then u times conjugate(u) is a positive rational unit, hence 1. Thus w/u^3 is a unit. Conversely a unit that is a cube in T(Q) has a unit root by valuations. To see surjectivity, for C in Cl(K)[3], take a fractional ideal A of class 2C. Conjugation negates ideal classes because A conjugate(A) is rational principal. Therefore B=A/conjugate(A) has class 4C=C, and B^3=(a) for some a. Since that ideal is anti-invariant, a has norm one by positivity. This realizes C. For the standard ideal conventions see the [Stacks Project, Dedekind domains](https://stacks.math.columbia.edu/tag/034O).

For the Eisenstein field the class obstruction is absent and the only residual issue is the unit. For fields other than Q(sqrt(-3)) the finite unit group has order prime to 3, and the class group is exactly the residual gate.

## Explicit obstruction invisible at 2, 3 and its own support

Put s=sqrt(-302), alpha=9+4s, and w=alpha/conjugate(alpha). The ring of integers is Z[s]. The norm of alpha is 4913=17^3, and the only possible common ideal factor of alpha and conjugate(alpha) would divide their sum 18 and lie above 17, which is impossible. At 17, s=+/-2 mod 17, so (alpha)=P^3 for one of the two split primes. The divided divisor equals P/conjugate(P). P cannot be principal: x^2+302y^2=17 has no integer solution. Its class has order exactly 3; the divided divisor has class 2[P], also nonzero. This w is not a global cube even though all its split valuations are multiples of 3.

It is a local norm-one cube at 2: 2 ramifies, the residual field is F_2, and cubing is bijective on local units by Hensel. The root has norm one because Q_2 has no nontrivial cube roots of unity. At 3 the field splits and w+1=18/(9-4s), so each unit coordinate is -1 mod 9. Each is a cube in Q_3: (1+3t)^3=1+9(t+3t^2+3t^3), and the polynomial in parentheses lifts any Z_3 target by Hensel. Pick the inverse cube root on the conjugate factor. At 17 it splits too: valuations are +/-3, and cubing is bijective on Z_17^*, since 3 is coprime to 16 and 17. This is a local cube even at its entire divisor support.

## The closed-point dictionary is a permutation matrix on a triangle

For w not +/-1, the three cube roots u in the norm-one torus over an algebraic closure correspond to the three roots x=u+u^-1 of

    x^3 - 3x - (w+w^-1)=0.

This is defined over Q and reversible: after base change to the quadratic algebra use u=(w+x)/(x^2-1); x=+/-1 is excluded. Conjugation swaps the two coordinates, replacing this expression by its inverse. Thus the correspondence respects the rational and local fields of definition. For w above, w=(-4751+72s)/4913; putting y=17x gives f(y)=y^3-867y+9502. Its discriminant is 432^2*906. More generally if K=Q(sqrt(D)) and w=a+b sqrt(D), the discriminant of the x-polynomial has square class -3D: it is 27(4-4a^2)=-108Db^2.

At a good prime let P be the 3-by-3 permutation matrix of the finite-field Frobenius on the three roots. The count of local lifts is tr(P), since these are the fixed roots and they lift uniquely. det(P) instead reports the orientation of a cyclic tournament on the roots (odd permutations reverse it). The two marked orientations descend over Q(sqrt(-3D)); forgetting which orientation was chosen discards the sign torsor. Neither an orientation nor orientation preservation implies a chosen root. At 5 in this example, f reduces to y^3+3y+2 and takes values 2,1,1,3,3; Frobenius is a 3-cycle, its determinant is +1 and its trace is zero. At 7 it fixes one root and reverses orientation; at 59 it fixes all three. The corresponding det(I-tP) values are 1-t^3, (1-t)(1-t^2), and (1-t)^3.

The canonical constant-line projector is (I+P+P^2)/3 on the 3-cycle. There is no integral Frobenius-equivariant projection onto that line at 3: invariant covectors are constant on the three coordinates, so pairing with (1,1,1) is divisible by 3. This statement is about the integral permutation lattice, not reduction at the arithmetic prime 3. It supplies a separate coefficient-ring obstruction even when a rational representation splits.

The upshot for a finite arithmetic test model: split-valuation data, the global ideal class, orientation and the Frobenius fixed-root report are distinct. A descent model keeping only orientations loses the 3-cycle derangement even after the correct quadratic orientation field is retained. This does not identify the norm-one torus with a Sunrise curve or extend the result to the actual analytic absolute-shtuka chart.
