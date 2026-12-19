# A Pythagorean switch preserves both solid lattices but moves the Pollock height

The [three-solid cubic parity dictionary](https://github.com/eliottcassidy2000/math/blob/39d5accac06dc7b2dc36bd88bbe35eaf621f8695/research/riemann-cubic-parity-petersen-odd-even-metagraph.md) separates the FCC lattice L (rhombic dodecahedral Voronoi cell) from its BCC dual L* (truncated-octahedral Voronoi cell). The [Pythagorean hinge](https://github.com/eliottcassidy2000/math/blob/df984656bd4151e4952c919d5ea9164b584806d/05-knowledge/results/pollock_hadwiger_pythagorean_hinge_20261129/README.md) keeps a circle radius but changes pair centers. The [orthogonal-moves archive](https://github.com/eliottcassidy2000/math/blob/df984656bd4151e4952c919d5ea9164b584806d/05-knowledge/results/orthogonal_prime_moves_pollock_moore_20261208.md) already gives a five-row unit-height trade. Here four slots are held at one total and one quadratic shell; the move changes the cubic height while acting trivially on the joint lattice quotient.

## The exact coincidence rotation and its residual mark

Use coprime positive integers a,b of opposite parity, c=a²+b², and the primitive Pythagorean rotation in the XY-plane with complex multiplier (a+bi)/(a−bi). Its denominator c is odd and its off-diagonal numerator 2ab is a multiple of four. Its integral coincidence plane (integer input and output) is exactly

    X+iY=(a−bi)(u+iv)  →  X'+iY'=(a+bi)(u+iv),  u,v∈Z.

Indeed (a+bi) and (a−bi) are coprime in Z[i]: a common Gaussian prime divides 2a and 2bi, hence 2 by gcd(a,b)=1, and the norms are odd. The coincidence plane has index c. The rotation preserves input coordinate parities whenever input and output are both integral. For L={X+Y+Z even} it therefore gives an isometry between coincidence sublattices of index c, not a rigid symmetry of the whole Voronoi cell.

To see what happens simultaneously on L*=Z³+Z(1,1,1)/2, set h=(1,1,1)/2. The coincidence sublattice in L* contains c h, and its image differs from c h by the integer vector (−b²−ab,−b²+ab,0), of even coordinate sum. The class of c h generates L*/L≅Z/4 because c is odd; the rotation preserves that class. The coincidence sublattice in L* maps onto the four quotient classes and intersects L in the FCC coincidence sublattice just described, so its index is also c. This acts as the identity on the full quotient, not only on the two parity sheets. It is an exact sense in which neither solid's relative lattice label notices the move.

## Every even difference, and no odd difference, on one shared shell

For F(v)=(v³−v)/6 take the four indices m+(±X±Y±Z)/2 with sign product +. Their total is 4m; their tetrahedral excess is D=[mQ+XYZ]/2 with Q=X²+Y²+Z². A Pythagorean switch keeps Q and Z, and direct multiplication gives

    X'Y'−XY = 2ab(u²−v²),
    D'−D = ab Z (u²−v²).

For any positive even shift 2^j k with odd k, take a=2^j,b=1,Z=1,u=(k+1)/2,v=(k−1)/2. The FCC condition holds at both ends because u,v have opposite parity, hence X,Y have opposite parity. Their difference in exact tetrahedral height is the desired 2^j k. Choose m sufficiently large that all four indices are at least 2, making all four summands positive. Add the same fifth summand to both sides if desired.

No two points of a fixed FCC shell have an odd tetrahedral difference, whether or not connected by a switch. In the all-even sheet the product term XYZ/2 is even. In a mixed sheet there are two odd coordinates and one even coordinate E; then Q≡2+E² mod 8, and XYZ/2 is odd exactly when Q≡6 mod 8. Therefore at fixed m and Q,

    D ≡ mQ/2 + [Q≡6 mod 8]  (mod 2).

For octahedral O(v)=(2v³+v)/3, the exact identity O(v)=4F(v)+v implies that these same fixed-total comparisons have differences four times as large. Thus the corresponding octahedral move spectrum is exactly the multiples of 8 (unchanged by adjoining three common positive terms for the seven-term problem). This is a difference spectrum across a family of shells, not coverage of one interval or of every absolute target.

## Sharp absolute cost of one prime-sized move

For any odd prime p, the smallest squared shell radius Q on which a **single coordinate-plane primitive Pythagorean rotation** gives tetrahedral difference 2p is exactly p²+5. The same minimum applies to octahedral difference 8p.

The lower bound uses the exact factorization of the difference into the marked parameters, not any congruence approximation. If p divides Z, then |Z|≥p and the rotating plane contributes c(u²+v²)≥5. If p divides one of a,b, their product must be exactly 2p since it is even and divides 2p. The smallest possible c is p²+4, and the remaining two factors have magnitudes 1, so Q≥p²+5. In the remaining case p divides u−v or u+v. Thus u²+v²≥p²/2, so Q≥5p²/2+1>p²+5. These cases exhaust the product. Equality is realized by a=2,b=1,u=1,v=0,Z=p: the paired coordinates are (2,−1,p) and (2,1,p).

The known five-slot unit trade is not contradicted: it changes the set of directions and is not a single rotation of this kind. Nor does the lower bound cover multi-axis chains. A practical next proof route is to test whether two or more axes can deliver a prime-sized correction on a shell of radius substantially less than p, or vary the total index sum to escape the fixed-shell parity altogether. None of these identities proves either remaining Pollock conjecture.

Exact integer checks: constructed positive-index witnesses for every even difference 2 through 400, verifying the shared norm and the full cubic sums independently.
