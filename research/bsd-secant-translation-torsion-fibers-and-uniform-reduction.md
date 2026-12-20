# When two translated secants share a sum: the torsion lane and uniform reduction

[Euler's translation lemma](https://github.com/eliottcassidy2000/math/blob/5bdbe61910d4338996836a6926294c08c3560458/research/euler-bsd-rational-translates-avoid-all-exceptional-pencils.md) uses secant slopes to eliminate exceptional pencils on rational translates of a fixed point. Two useful refinements retain different information. Paired conjugates with a rational elliptic sum have **only vertical** exceptions, organized in an exact rational-torsion coset. For a generic rational translate one can also eliminate every nontrivial pencil defect on *all* residue Frobenius cycles of length at least three, outside finitely many primes. Neither result transports the BSD kernel estimate from one supported point to another.

## The rational-sum lane

Let K=Q(P) have degree D>3, and let g be a nontrivial involution with T_g=P+gP rational in the elliptic group. For any rational S, every conjugate pair of the type (P+S,gP+S) has the same line-section third point -T_g-2S. If a pencil direction is rational, its secant and every conjugate secant are parallel. There is a disjoint conjugate pair: the blocks of the restriction map to K^g each have size two, and D>2. The two projective lines then share both their point at infinity and the third point. Unless the third point is at infinity, they would coincide and contain four distinct cubic points. Thus the only possible direction is vertical and necessarily [2]S=-T_g. Conversely at such an S the vertical x-pencil has equal values on the pair and is bad; its relative degree is exactly two. This replaces a bound of 12 by at most |E(Q)[2]|≤4 for each rational-sum pair.

The exceptional translations from *all* rational-sum involutions have one common torsion description. The subgroup of Aut_Q(K) sending P to P+T with T∈E(Q) maps injectively to a finite subgroup A of E(Q)_tors; group composition adds T, and the kernel fixes P. If at least one rational-sum involution g₀ exists, every automorphism taking P to -P+T with T rational is in the single reflection coset of that translation subgroup. Indeed composing two such sign actions on P yields a rational translation by the difference of their T values; a map acting by minus sign squares to the identity. The T values of the coset are exactly T_g₀+A. Its bad translates are therefore
```
{ S∈E(Q): [2]S ∈ -T_g₀ + A }.
```
If nonempty, this is one coset of [2]^(-1)(A) in E(Q), of size
```
|E(Q)[2]| · |A ∩ [2]E(Q)|.
```
The formula counts rational points, so it is exact even when some rational T values are not twice a rational point. No two rational-sum involutions can give an exception at the same S, since the common sum would then determine gP and thus g.

## All directions in almost all residue fibres of length at least three

Work in the normal closure and name the D conjugates P_i. Use Euler's secant property: as S varies, distinct unordered pairs yield different degree-six slope maps, hence pair slopes coincide at at most 12 geometric translates. Separately, three specified translates are collinear exactly when
```
[3]S=−P_i−P_j−P_k
```
in the elliptic group; each such equality has at most nine solutions in characteristic zero. Exclude these finite sets and the translates sending a conjugate to O. If E(Q) is infinite there is a rational S left. For this one S, all unordered pair slopes are distinct as projective values, and no three shifted conjugates are collinear. These two facts persist outside a finite set of rational primes: use a model over the normal closure, remove the bad-reduction and denominator primes, then remove the finite supports of the nonzero coordinate differences and homogeneous slope/collinearity determinants.

At any remaining prime, fix a Frobenius orbit on these D shifted points with size e. For any pencil over the residue prime field, its value on this orbit has equal fibres with size dividing e (restriction of the transitive cyclic action). A bad pencil of relative degree three would give three collinear orbit points. One of relative degree two would, if e>2, give **two** different unordered pairs with parallel secants. Both are impossible. Therefore every pencil is primitive on every orbit with e≥3. At e=2 there is precisely one nonprimitive direction, namely the unique secant direction of the two conjugate residues, which is Frobenius-fixed. At e=1 every value is already in the base field. As a separate variant, if only finitely many preselected rational directions matter, exclude the secant coincidences with those fixed directions (at most six per pair and direction); outside finitely many primes those named pencils are then primitive even on the size-two orbits.

## Earlier geometry in the arithmetic probe

* [Mazur cusp sectors](https://github.com/eliottcassidy2000/math/commit/9c0a0c9a47c373b95e9d0118e6156193cbc09e5c): keeping actual rational torsion, not only its order, decides which translation coset has rational lifts.
* [Named double-coset sectors](https://github.com/eliottcassidy2000/math/blob/7efcf390dce1c05fd2a20c87e8178b2878dba898/research/gauss-bsd-rationality-named-sector-double-coset.md): the conclusion applies to each named Frobenius orbit; pooling marginal counts would lose the size-two exception.
* [Dyadic harmonic center](https://github.com/eliottcassidy2000/math/blob/30d41e427f3b6f0116324e2edfc5efa5a1704295/research/bsd-dihedral-two-power-pencil-harmonic-center.md): the affine midpoint used there and the elliptic sum used here must not be identified. Here an exact group-law sum pins a third intersection; there a signed Fourier comparison pins an affine center.
