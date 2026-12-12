# Integral gluing detects whether three perspectives are coplanar

2026-12-12. Ramanujan's planar result gives k(p+1−k)−1 mod-p gluing digits for a partition of the directions on F_p². We prove an ambient-dimension shift for every direction configuration, then classify independent directions. In dimension three these distinguish two triples with exactly the same rational rank.

Let V=F_p^d, L_d the integral zero-sum point lattice, D a set of nonzero dual directions up to scaling. Let U be the rational Fourier subspace of those directions (each consists of the nonconstant functions of its linear form), and P_D the rational projection from L_d onto U. The gluing quotient is
```
G_d(D)=L_d / ((L_d∩U)+(L_d∩ker P_D))
      ≅ P_D(L_d)/(L_d∩U).
```
The last map is P_D itself. The rational rank r_U=|D|(p−1) is insensitive to the relative directions.

## Ambient inflation

Suppose D spans an r-dimensional dual space, and realize it on the quotient V→F_p^r. Each fiber has p^(d−r) points. Write ρ for summing input coefficients across fibers and i for repeating a function across each fiber. The ambient projection is i P_D^(r) ρ / p^(d−r): first average over the forgotten kernel, then project on the base. The pushforward ρ maps L_d onto L_r, and the ambient integral intersection is exactly the repeat of the base integral intersection K_r=L_r∩U_r. It follows that
```
G_d(D) ≅ P_D^(r)(L_r) / (p^(d−r) K_r).
```
Therefore **every Smith factor of the base gluing increases by p^(d−r)**, keeping enough trivial factors to make their count r_U. This works for any configuration D, not just a partition with three directions.

## Independent directions

Take k≤d independent forms in dimension d≥2; by change of basis they are the first k coordinates. Set M=p^(d−1), the number of points in a coordinate fiber. The projection onto their combined nonconstant Fourier spaces is the sum of their coordinate marginals divided by M. Each marginal f_i is a p-entry zero-sum integer vector, and all k can be prescribed independently. For example the summands supported on a single coordinate axis realize any one marginal with all the others zero.

For integrality on all of V, the numerator Σ_i f_i(x_i) must vanish modulo M at every point. Vary one coordinate at a time: this is equivalent to each f_i being a constant residue r_i mod M with Σ_i r_i=0. Its zero sum also says p r_i=0 mod M. Thus the joint marginal group modulo M is (Z/M)^[k(p−1)] with an elementary subgroup (Z/p)^(k−1) to quotient out. This subgroup lies in the highest p-digit and any basis change over F_p there lifts to an integral Smith-basis change modulo M. Hence for independent directions
```
G_d(D) ≅ (Z/p^(d−1))^[k(p−2)+1] ⊕ (Z/p^(d−2))^[k−1].
```
When d=2, the second factors are trivial.

## The three-dimensional experiment

Three independent forms have p²-factor multiplicity 3p−5 and p-factor multiplicity 2. Three distinct coplanar forms, applying the ambient shift to the planar theorem (base multiplicities 3p−7 for p and 4 for 1), have p²-factor multiplicity 3p−7 and p-factor multiplicity 4. Thus independence changes exactly **two** congruences from one digit to two, even though both rational ranks are 3(p−1). At p=5 the two types are (25^10,5^2) and (25^8,5^4), and at p=3 they are (9^4,3^2) and (9^2,3^4); notation here lists cyclic invariant-factor orders and multiplicities. I checked both by direct modular Smith elimination of the projection numerator on the 27- and 125-point grids.

This is a finite test of “perspectives as dimensions”: equal numbers of homogeneous local views need not encode the same integral module; linear dependence shows up as a change of prime-power depth, not merely a change in the number of directions.

Planar input: https://github.com/eliottcassidy2000/math/commit/d5f2826c4029851957769953e4d059ebd3f2f251 .
