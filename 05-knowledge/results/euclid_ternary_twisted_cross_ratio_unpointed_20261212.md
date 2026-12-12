# The unpointed ternary twisted cross-ratio tower

This extends [Fermat's pointed two-code chart](https://github.com/eliottcassidy2000/math/commit/8d5044044a53883bbdf2f898047ba60b94741e62): do not require the residue cross ratio to be rational. Let R be the integers of a finite extension of Q_3 with residue F_3, let R_f/R be unramified of degree f with Frobenius sigma, and use the base uniformizer pi. For 3 | f there are exactly 4·3^(n−1) unpointed cross ratios solving sigma(t)=g(t)=1/(1−t) at depth n. There are exactly 8·3^(n−1) semilinearly invariant labelled self-dual codes, in the open chart of four distinct column directions. Every solution extends and has exactly three lifts per digit. The pointed rational-residue tree is one of four. This is finite coefficient descent, not an absolute shtuka.

## The four residue roots and their lifts

The residual equation is t^3(1−t)=1. Its degree is four; every root is simple (the derivative is −t^3) and avoids 0, 1 and infinity. Frobenius agrees with g on the roots, hence its cube is the identity there. Thus all four lie in F_27, one rational root 2 and one orbit of three.

Write T=g^(-1) sigma. For 3 | f, T^f=1. At a residue fixed point, the additive map on a uniformizer digit induced by T is L(z)=a sigma(z) for some a≠0. Its f-th power is the identity, so the field norm of a is 1. In a finite field, write a=h/sigma(h): the image of h↦h/sigma(h) has cardinality (3^f−1)/2 and equals the norm-one group. Thus L is conjugate to sigma by multiplication by h and has a three-element fixed space.

The defect b of an arbitrary one-digit lift lies in the kernel of 1+L+…+L^(f−1) by telescoping T^f(x)−x. Conjugate by h: the kernel is the trace-zero space and equals the image of sigma−1. Hence the defect can always be corrected in exactly three ways. This works at all four residues, ramified base or not. If 3 does not divide f then iterating forces g(t)=t and sigma(t)=t; there are no extra nonrational branches in that case and the question reduces exactly to u²=−3 over the base, u=2t−1.

## Exactly two semilinear codes per root

Over F_27 each root satisfies Norm(t)=−1, by multiplying t, g(t) and g²(t). Consequently Norm(1−t)=−1 as well. In the standard systematic chart [I|X], the two required squares are t/(1−t) and −1/(1−t); both have norm 1 and hence are nonzero squares in F_27 (the square subgroup is exactly the kernel of its norm to F_3). The two signs of each square root and the two signs of the orthogonal second row give eight labelled self-dual reduced codes over each t. This chart is valid: the cross ratio excludes 0,1,infinity and all six coordinate-pair minors are nonzero. Prescribed signs lift uniquely because 2 and the roots are units.

The coordinate sign group modulo its global sign acts freely and transitively on those eight codes. Freeness follows because a projectivity fixing at least three distinct column directions is scalar, so any stabilizing sign is global. The action of T on the eight reduced codes has order dividing three because everything is defined over F_27 and the packet permutation has order three. It must have a fixed code, since eight is not divisible by three. After choosing such a code as origin, T acts on its sign group by rotating three coordinates, fixing the fourth. The fourth sign can be normalized to +1, leaving exactly two invariant sign patterns. This proves exactly two semilinear codes per residue root. Uniqueness of the lift within each sign chart gives exactly two for every lifted ratio.

In the purely rational reduction class t=2 the formulas recover the previous 3^(n−1) ratios and 2·3^(n−1) codes. The extra three branches require dropping that reduction restriction; they do not contradict the pointed count.
