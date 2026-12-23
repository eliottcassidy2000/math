# Cycle 071 — complete arbitrary depth-menu rational spectrum theorem

Manifest 000071 title only, pinned archive; no operational material. Independent algebraic theorem. Roots: [named jet hitting-set realization](https://github.com/eliottcassidy2000/math/commit/e586b85a6f9f2c417d7996f004332ab39737fbfc), [simultaneous prime-power balanced cuts](https://github.com/eliottcassidy2000/math/commit/be86f6aba416372410cded62161a169568d96a2b), [affine stabilizer centers](https://github.com/eliottcassidy2000/math/commit/4f739e4f96177d50f01d7c9b039638345b56dffa). Completes 067-070 for every composite menu and overlapping prime support.

THEOREM. For any finite nonempty positive integer read menu d_1,...,d_s, the exact minimum common degree of distinct rational monic polynomials with identical powered spectra at EVERY read is
      min_{prime sets S: each d_i divisible by some p in S} product_{p in S}(p-1).
If any d_i=1 this minimum is infinity (injective at every rank). The minimum is attained by integer monic polynomials with nonzero roots. Equivalently the only universal capacity obstruction is a weighted hitting set on the prime support of the depths; individual exponent heights do not enter this global worst case. This is a precise theorem about whole spectra, not about one trace per depth.

Upper bound: choose a minimizing prime set S. By 070, a degree phi(product S) rational collision exists at every prime in S, via the explicit Gauss-sum construction. Equality of powered multiset at a prime implies equality at each multiple of the prime. Hence every requested read is covered.

Lower bound: take a nontrivial rational collision, cancel common roots, and partition nonzero roots by equal D-th power, D=lcm_i d_i. In each coset alpha*mu_D the signed multiplicities f on product_p Z/p^e_p have zero sum on every fiber of the d_i power map. Each such fiber can vary only the coordinates p dividing d_i (possibly only deeper digits in those coordinates). This holds because any collision at a read d_i implies equality of D-th powers.

Fix one coset with nonzero f and let M be number of its Galois conjugate cosets. Its stabilizer acts as finite affine group H on Z/D, with multiplier projection U<=units(Z/D) and translation kernel T. By CRT T is product of p-primary translation subgroups T_p; if T_p nontrivial then |T_p|>=p. The image of U modulo all p in product F_p^* has index <=M by Galois surjectivity onto cyclotomic units and index-M stabilizer.

Call p an automatic hit if T_p nontrivial OR its multiplier projection modulo p is trivial. For every other p, T_p=0 and the coordinate affine image modulo p^e_p is abelian: commutators lie in T, trivial there. Some multiplier u is not1 mod p, so u-1 is invertible mod p^e_p. Its affine transformation has unique fixed point c_p, and all coordinate actions commute with it, hence share c_p.

For a nonzero cell x, call p a hit if automatic or x_p!=c_p. If some read d_i has no hit, every coordinate it can change is nonautomatic and currently equals its fixed point c_p. The zero fiber-sum at d_i implies a SECOND nonzero cell in that fiber. It changes at least one of those coordinates, increasing the hit set, and cannot remove any existing hit. Iterate finitely to find a nonzero cell whose hit set S intersects every read prime support.

The orbit under H of this chosen x has size |T| |U|/|H_x|. Projection H_x->U is injective because nonzero translations fix no point. For hit p with T_p=0, projection of H_x to F_p^* is trivial: either automatic by trivial multiplier, or fixing x_p!=c_p requires u-1 nonunit, so u=1 mod p. Write S_0 for such primes and S_T for hit primes with T_p nontrivial. Then
   |H x| >= |T| * |proj_(S_0)(U mod p)|.
Across M conjugate cosets, M*|proj_(S_0)(U mod p)| >= product_(p in S_0)(p-1), because this image has index <=M in the full product. Also |T|>=prod_(p in S_T) p >=prod_(p in S_T)(p-1). Therefore full Galois orbit of x has size >=prod_(p in S)(p-1). All its entries have the SAME nonzero signed multiplicity (rational polynomials), so one of the two polynomials needs at least that many roots. Their common degree is thus >= minimum hitting-set product. This completes proof.

Examples: menu {6,10,15} first fails at rank2 (hit {2,3}); menu {15,35,21} at rank8 (hit {3,5}); {4,9,25} at rank8 (hit {2,3,5}); {6,35,55} at rank4 (hit {2,5}). The three reads 2,3,5 give rank8, but the depth2 read is free in product capacity. For prime-power exponents no change in optimum.

Exact finite controls: all monic degree1..4 integer polynomials with coefficients -2..2 and nonzero constant, menu pairs and triples among depths2..12. For every rank strictly below computed hitting-set minimum, first n traces of each powered polynomial via BigInt Newton recurrence checked for collision. 572 menu/rank instances, 74,560 polynomial-menu checks, no collision. Upper witnesses from 069 give exact equality for every menu by construction, not by this finite scan.

This is an exact universal reconstruction budget for rational matrices' semisimple spectra through mixed Frobenius depths. It distinguishes named overlap from raw aggregate counts, connecting the abstract-structures Smith and prime-menu work. Not a global absolute shtuka, BSD or cryptographic claim.
