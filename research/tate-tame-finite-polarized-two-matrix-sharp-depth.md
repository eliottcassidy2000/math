# Finite tame Tate torsion: exact polarized comparison even when the line is not intrinsic

Continue the [polarized Tate boundary](../05-knowledge/results/absolute_shtuka_integral_research_20261209/README.md) and the [full-tower minimal packet](../05-knowledge/results/hadamard_absolute_tate_minimal_coefficient_packet_20261212.md). The new point is a finite-level comparison. The familiar proof using the unique rational cyclotomic line does not work directly modulo ell^n, especially at ell=2. A two-matrix determinant calculation gives an exact replacement. This is not a global shtuka or a height bound.

Let K be a finite extension of Q_p with residue field of size Q. Fix ell!=p and compare Tate curves E_q and E_q' with thicknesses m,m'>0. Read E_q[ell^n] with Weil pairing into the fixed target, without choosing a line or a basis as part of the read. In Tate's [multiplicative uniformization](https://people.math.harvard.edu/~ctm/home/text/others/tate/tate-unif/tate-unif.pdf), roots of unity and a root of q give the usual triangular matrices. Fix a uniformizer, a common tame generator on its ell^n-th roots, and an arithmetic Frobenius lift fixing those roots. The action factors through tame inertia and Frobenius at this coefficient prime: roots of a unit of degree prime to p can be taken over the maximal unramified extension by Hensel lifting. In the common frame the two generator matrices are
```
I_m = [1 m; 0 1],       F_u = [Q u; 0 1]        mod ell^n.
```
Here the Frobenius lift can first be chosen in the unramified plus uniformizer-root splitting field with the specified action, then extended to a Galois element. The lift and the choice of unit root change u only by a multiple of Q-1 (if the uniformizer frame is kept fixed). Put k=min(n,v_ell(Q-1)). The residue u mod ell^k is the tame Teichmüller component of the Kummer class, in a fixed cyclic coordinate: over the residue field, for an ell^n-th root beta of the unit, Frobenius acts by beta^(Q-1), and changing beta by an ell^n-th root of unity changes this by its (Q-1)-st power. For a generator of the residue field's multiplicative group, the resulting quotient class has order ell^k. Thus all values of u mod ell^k are possible while m is held fixed.

## Exact finite comparison

The two unmarked polarized modules are isomorphic **if and only if** there is a unit a mod ell^n such that
```
m' = a^2 m mod ell^n,       u' = a^2 u mod ell^k.
```
This is the same square action found in the full towers, but here it holds even without assuming every isomorphism preserves a prescribed finite cyclotomic line.

Indeed, write an arbitrary intertwiner P=[a b;c d] with ad−bc=1. From P I_m=I_m' P obtain mc=m'c=0 and ma=m'd. From P F_u=F_u' P obtain uc=u'c=0, (Q−1)c=0, and au−du'=(Q−1)b. Multiply the two off-diagonal equalities by a, and use ad=1+bc. The possible lower-left mixing disappears because it annihilates m' and u'. If a is not a unit, the determinant makes c a unit, forcing m=m'=u=u'=Q−1=0 in the ring; both generator actions are then trivial and the criterion holds with a=1. Conversely choose c=0, d=a^(-1); the displayed congruences let one solve the single remaining equation for b because the ideal (Q−1)=(ell^k). This supplies a polarized intertwiner for both generators.

This argument does not claim that the cyclotomic line is intrinsic at a finite level. It says that the extra mixing possible at that level cannot create additional ambiguity in these two Kummer readings.

## Sharp finite precision once the integer thickness is marked

Put S=v_ell(Q−1)>0 and r=v_ell(m). The least n which recovers the entire ell-primary Teichmüller coordinate at this fixed m is
```
ell >= 5:  r+S
ell = 3:   1 if S=1; otherwise r+S
ell = 2:   S if S<=3; otherwise r+S.
```
For n<S even a fixed marked frame would lose some torsion digits. For n>=S an allowed square scalar must be 1 modulo ell^(max(0,n−r)); it acts trivially on all tame components precisely if all such squares are 1 modulo ell^S. For odd ell the square map is onto principal units; already modulo ell it has a nontrivial image for ell>=5 but a trivial image for ell=3. For ell=2 its image is exactly 1+8 Z_2 (successive lifting from odd roots proves surjectivity there). These give the displayed exact depths. For lower levels not excluded by n<S, choose a unit Teichmüller coordinate and multiply it by a permissible square that is not 1 modulo ell^S to realize an actual collision. If S=0 there is no ell-primary Teichmüller coordinate to read.

Example: over Q_17, the coefficient-2 tame unit has S=4. At thickness with v_2(m)=r, full polarized 2-torsion truncated at level n=r+3 still confuses two coordinates related by the square 9; level r+4 distinguishes all 16. Over Q_11, coefficient 2 sees the order-two factor already at n=1, while coefficient 5 needs n=v_5(m)+1 for the order-five factor.

This gives a finite, testable reading rule for the tame part of a local modification, including the exceptional behavior at 2. It supplies neither the principal-unit register at p nor a comparison across places. Scholze's [Rio survey](https://www.math.uni-bonn.de/people/scholze/Rio.pdf#page=21) and [Gestalten Lecture IX](https://people.mpim-bonn.mpg.de/scholze/Gestalten.pdf#page=85) motivate separating those missing comparisons from this local object.
