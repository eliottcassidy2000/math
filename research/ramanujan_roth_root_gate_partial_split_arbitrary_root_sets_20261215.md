# An arbitrary partial root set can attain the optimal Roth gate degree

The [root-gate Fourier calculation](https://github.com/eliottcassidy2000/math/blob/1b28317988a537dc4b5297d8154ce06c6c5c15e1/research/roth_fixed_axis_root_gate_exact_fourier_degree_binomial_extremizer_20261215.md) proves rigidity if every root is a rational unit: only split binomials realize its lowest degree. The partially split situation is different. Given **any** r distinct unit roots S⊂F_p^×, there is a squarefree degree-2r polynomial with exactly these rational unit roots attaining the lower gate degree p−1−r. If neither axis may be a root, degree 2r+1 still suffices for p>4(r+1)(2r+1). Use the shadow-degree conclusion for p−1>3 deg(f), as in the cited theorem. This constructs finite-field forms, not one integral form working at every prime or a new source row.

## Root weights by interpolation

Put g(t)=∏_(a∈S)(t−a). Write f=gh. The exact equality condition in the Fourier calculation is that a² f'(a)g'(a) is constant on S. Pick the unique polynomial h₀ of degree <r such that
    
    h₀(a) = 1 / [a² g'(a)²],   a∈S.
    
Then every h≡h₀ mod g gives precisely the equality weights; h is coprime to g. The remaining task is to pick its other roots rather than merely satisfy the marked reads.

## Degree 2r, preserving exactly the named unit roots

Consider h_c=h₀+c g. Every candidate t in F_p outside S and 0 forbids exactly one c if we ask that h_c(t)≠0. Consequently at least r+1 choices of c give no additional rational unit root. Discard c=0 to ensure degree r.

A repeated root of h_c must be a critical point of h₀/g; its derivative numerator h₀'g−h₀g' has degree at most 2r−2 and is not zero, since the rational function has genuine simple poles. Distinct c share no critical roots. Among the surviving c, every repeated root must be nonrational or zero. Nonrational repeated roots come in Galois orbits of at least two critical points. At most one c can instead use the rational critical point 0. Thus at most r−1 surviving choices have repeated roots (with the same conclusion when 0 is critical, consuming a single point and leaving at most 2r−3). At least one allowed nonzero c remains. This gives squarefree f of degree 2r with exactly S as unit root set, although zero can be a simple root.

For r=2, S={1,2} over p>7 illustrates why a third degree need not suffice. A linear h realizing the weight criterion is proportional to the prescribed h₀, which has an extra root 7/3, and a constant cannot realize the two different weights. Thus degree four is necessary for this set.

## Avoiding both named axes in degree 2r+1

Take h=h₀+(u t+v)g with uniform u,v in F_p. For t outside S (including zero), the bad-root event has probability 1/p, and any two distinct such events are independent. Let Y be the number of rational roots of h and n=p−r. Since Y≤r+1,

    Pr(Y=0) = 1−EY+E[(Y−1)₊]
             ≥ 1−n/p+n(n−1)/[(r+1)p²].

For each u, the derivative numerator of h₀/g+ut has degree at most 2r and cannot be zero because of the simple poles. So at most 2r values of v give a repeated root. Discarding those and u=0 costs at most (2r+1)/p, smaller than the displayed lower bound when p>4(r+1)(2r+1). The surviving h gives f of degree 2r+1 with no root at zero or infinity, and exactly the prescribed unit roots.

The [marked root-gate atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/09f78024feb860c4532b4a2072b5941c3a153a4b/abstract-concepts/root-gate-fourier-moments-and-binomial-rigidity.md) and [multiplication of marked polynomials](https://github.com/eliottcassidy2000/translations/commit/c88b31a98d24f18a5fdb5234680259f8a0c1acf6) distinguish control of a finite gate from its degree. A simple pole calculation pays for squarefreeness here, not for the independent Fermat-quotient constant.
