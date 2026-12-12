# Semilinear dihedral orbits of ordered projective prime-gons

Extends [Hadamard's pentagon count](https://github.com/eliottcassidy2000/math/blob/83a2f192b6dbbda5bdf8bf3cc0cc2a1aa573304b/05-knowledge/results/hadamard_affine_guard_pentagon_frobenius_orbits_20261212.md) from five directions to any odd prime number L≥5. The objects are distinct points of the projective line, cyclically ordered up to rotation and reversal. This does not assume that a longer cycle automatically satisfies every nonconsecutive determinant guard.

Write X for ordered L-tuples of distinct elements of P^1(F_(2^f)) modulo PGL2. Put t=(L−1)/2. For d|f put Q=2^d and e=f/d, and define
```
B(Q) = (Q−2)(Q−3)···(Q−L+1)                         (L−3 factors)
R(Q,e) = (Q^L−Q)/(Q(Q²−1))                          if L divides e
         t · [ L divides Q−1 or Q+1 ]                otherwise
S(Q,e) = product_(j=1..t−1) (Q²−Q−2j)              if e is even
         product_(j=1..t−1) (Q−2j)                   if e is odd.
```
A falling product is interpreted as zero if fewer choices are available. Then the number of orbits under the full semilinear action and the dihedral action is
```
sum_(d|f) phi(f/d) · [ B(Q)+(L−1) R(Q,e)+L S(Q,e) ] /(2 L f).
```

For sigma a field automorphism of order e, combine it with a dihedral permutation g of the positions. If g=1, normalize the first three coordinates and choose all remaining ones over F_Q, giving B(Q).

If g is a nontrivial rotation and L|e, a fixed normalized tuple is defined over F_(Q^L), since (g sigma)^L=sigma^L. As in the pentagon proof, the semilinear map realizing the prescribed permutation has Lth power identity: it fixes at least three points, and in characteristic two projectivities have unique determinant-one lifts. Finite-field descent (sum the semilinear iterates and use independence of field automorphisms) converts this map to pure field Frobenius in an invariant basis. The first point has degree exactly L, so determines the other L−1 points, and there are Q^L−Q choices. Descent representatives are equivalent exactly under PGL2(F_Q), freely, since their conjugating map is fixed by Frobenius on three points.

If g is a nontrivial rotation and L does not divide e, the coprime orders force separate invariance under g and sigma in X. Over F_Q the tuple is an orbit of an order-L projectivity M, with specified starting position. M is semisimple with eigenvalue ratio of order L, modulo inversion, and is split when L|Q−1 and nonsplit when L|Q+1; otherwise none exists. This gives t projective conjugacy classes. For each M the centralizer acts freely on the permitted first points, since fixing the first fixes all its L images. The centralizer has Q−1 elements in the split case (diagonal torus modulo scalars) and Q+1 in the nonsplit case (F_(Q²)^* modulo F_Q^*). There are exactly that many first points in each case: omit two fixed points in the split case, or omit none in the nonsplit case. Hence one class per M class.

For a reflection there is one fixed position and t transposed pairs. If e is even, descend to the quadratic fixed extension just as in the rotation proof. Choose the fixed point over F_Q and then one ordered representative for each specified pair among the non-rational points, excluding previously occupied pairs. This gives (Q+1) product_(j=0..t−1)(Q²−Q−2j) choices, modulo the free action of PGL2(F_Q); cancelling the j=0 factor gives S. If e is odd, the coprime argument again separates reflection and field invariance. There is one conjugacy class of nonidentity involution in PGL2(F_Q) in characteristic two: it acts as a translation on the affine line, and its centralizer there consists of the Q translations. The fixed position uses its fixed point at infinity, and the count of ordered first members of the t pairs is product_(j=0..t−1)(Q−2j). Quotienting by Q gives the other S. Burnside completes the count.

## Fixed geometric classes with no two-element-field representative

Take f=L and the generator sigma of Gal(F_(2^L)/F_2). The identity and mirror terms vanish. Twisted Burnside gives exactly
```
(L−1)(2^L−2)/(12L)
```
geometric dihedral classes invariant under sigma, none admitting an F2 tuple. More finely, for each step type in (Z/L)^*/±, there are exactly (2^L−2)/(6L) such classes. In fact, no nontrivial geometric rotation fixes these twisted tuples: if it did, the sigma-fixed condition would hold in X, forcing an F2 tuple. Geometric reflection is impossible as well: applying sigma to it conjugates it by the nonzero rotation step, producing a second fixing reflection, hence a fixing rotation. Thus each dihedral orbit has trivial stabilizer, and for a specified signed step it has L representatives of that twist. Counts for L=5,7,11,13 are 2,9,155,630, respectively.

This generalizes the projective-direction descent comparison, not its integral-lattice lift. It shows precisely which finite Frobenius classes need a cyclic transport mark even though their geometric quotient is fixed.
