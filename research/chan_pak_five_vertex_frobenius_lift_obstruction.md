# A five-vertex tournament whose marked path hypersurface has no Frobenius lift

The [marked Hamilton polynomial](https://github.com/eliottcassidy2000/math/blob/d5dda3218a1d94bcacfc724ae7395523b4f6123d/research/schanuel_hamilton_path_marked_singleton_factorization.md) has a sharp arithmetic use beyond Schanuel separation. A specific strong five-vertex board gives a torus hypersurface that **does not lift its Frobenius even modulo 9**. This is an unconditional finite obstruction, not a disproof of an absolute shtuka.

For \(T\) the cyclic tournament on \(\mathbb Z/5\), with arrows \(i\to i+1,i+2\), let \(P(X)\) be its marked path polynomial and
\[
 A=(\mathbb Z/9)[X_e^{\pm1}:e\in E(T)]/(P).
\]
There is no \(\mathbb Z/9\)-algebra endomorphism of \(A\) reducing to (absolute) Frobenius on \(A/3A\).

## Proof at the synchronized unit chart

The Hamilton paths starting at 0 are exactly
\[
 01234,\quad02341,\quad02413.
\]
Translation gives all fifteen. The three starts use respectively \((4,0),(2,2),(0,4)\) arcs of the two translation types. Consequently every arc occurs in six paths. In particular
\[
P(\mathbf1)=15,\qquad \partial_eP(\mathbf1)=6\quad\text{for all }e.
\]
A hypothetical lift must send each variable to \(X_e^3+3G_e\), with \(G_e\) represented by a Laurent polynomial. As it preserves the relation, one has the polynomial identity \(P(X^3+3G)=K(X)P(X)\bmod9\). Modulo 3, Frobenius gives \(K\equiv P^2\), cancelling the nonzero polynomial \(P\) in the mod-3 Laurent domain. Thus \(K(\mathbf1)\) is a multiple of 3, and the right side at \(\mathbf1\) is zero mod 9. The left side is \(15+3\sum_e6G_e(\mathbf1)=6\bmod9\), a contradiction. The unit chart is a point of the special fiber, not falsely assumed to be a point of the lifted hypersurface.

More generally the first-order carry for a polynomial \(P\) at \(p\) is
\[
\Delta_p(X)=\frac{P(X^p)-P(X)^p}{p}.
\]
The variable corrections \(pG_e\) can change its residue only by \(\sum_e(\partial_e P)(X)^pG_e\) on \(P=0\bmod p\). For this tournament all derivative terms vanish at the marked chart and \(\Delta_3(\mathbf1)=2\bmod3\). It is the nonzero vertical coordinate that an equal-mod-3 comparison would forget. A graph comparison can retain that coordinate: on the paired torus write \(Y=X^3\) and record \(P(Y)-P(X)^3=3\Delta_3(X)\), instead of insisting that the two zero loci be identified by a self-map.

## The monomial obstruction at every prime

For any tournament with a nontrivial strong component, its marked path relation is not preserved by \(X\mapsto X^p\) over \(\mathbb Q\), for any prime \(p\). Set all boundary contact variables to 1, specialize the chosen component to a directed Hamilton cycle, and the other components to single spanning paths. These substitutions use only 0 and 1 and commute with the power operation. They turn \(P\) into \(\sum_i\prod_{j\ne i} X_j\). In the Laurent ring invert the surviving variables, so this is a unit times \(\sum_i y_i\). But \(\sum_i y_i\) does not divide \(\sum_i y_i^p\): set \(y_1=y_2=1,y_3=-2\) and all further \(y_i=0\) in the polynomial ring after clearing monomial denominators. The linear sum is coprime to every variable. Likewise, any forced monomial factors of the original polynomial automatically divide \(P(X^p)\), so Laurent divisibility before the specialization would have implied polynomial divisibility there. This monomial obstruction alone would allow corrections; the five-vertex calculation rules out all first-order corrections in its particular chart.

The point of joining the two tests is that Schanuel separates identities in the generic marked chart, whereas a carry and its Jacobian determine whether a chosen relation can actually be transported integrally at a prime. They are logically independent, and the failure here is exhibited on a named physical tournament with fifteen paths, not on an unrelated arithmetic polynomial.