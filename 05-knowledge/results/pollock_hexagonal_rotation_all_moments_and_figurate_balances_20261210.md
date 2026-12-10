# Rational hexagons preserve every moment through degree five

December 10, 2026. The [rational cubic rotation packets](pollock_first_unpaired_rational_cubic_rotation_packets_20261210.md) and [Euler's dihedral derivative construction](https://app.slack.com/archives/C0CR5PHT4LR/p1796910240103029) realize unweighted cancellations at a prescribed top degree. There is a norm-preserving variant: two rotated polygons have the same full moment record below their first nonzero angular frequency. This produces simultaneous equal sums of distinct positive figurate numbers after translating, not only top-power cancellation.

## The rational hexagon, with an explicitly nonzero sixth defect

Use the six coefficient pairs of each list:
    A = (7,0),(0,7),(−7,7),(−7,0),(0,−7),(7,−7);
    B = (3,−8),(8,−5),(5,3),(−3,8),(−8,5),(−5,−3).
For every polynomial P of degree at most five, identically in X,Y,Z,
    Σ_(a,b in A) P(7Y+aX+bZ) = Σ_(a,b in B) P(7Y+aX+bZ).
No affine linear form coincides across the two lists. Take integer X,Z outside the finitely many equality lines and take a sufficiently large positive integer Y to make all twelve indices positive and distinct. The identities then hold simultaneously for ordinary powers, triangular, tetrahedral, four-simplex and five-simplex numbers, and for any other polynomial sequence of degree at most five. In degree six, the difference at X=1,Y=Z=0 is
    4·7^6−2(3^6+8^6+5^6)=−86400.
Thus the equality is exact up to degree five, but not a disguised equality at every degree.

For odd fifth powers, take the six forms on A and the negatives of the six forms on B. Their sum of powers vanishes, all 12 directions are distinct, and they span rank three. They lie on one smooth conic in the projective coefficient plane. Evaluating quintics on that conic has degree ten in the binary parameter, so any 11 distinct points are independent and the 12-point relation has full support. This is a quintic version of the [cubic rotation packet](pollock_first_unpaired_rational_cubic_rotation_packets_20261210.md), with every *lower* moment also matched, and gives a one-parameter family before denominator clearing.

## Norm-plane construction for the two-dimensional tiling clocks and higher polygons

Fix an integer k≥3, write t=2cos(2π/k), and work in K=Q(t) in its designated real embedding. On coefficient pairs use the matrix
    R(a,b)=(−b,a+t b),
which preserves q(a,b)=a²+t ab+b². It has eigenvalues exp(±2πi/k), determinant 1, and linear order k. The norm form is positive definite, so a real linear isometry conjugates R to the ordinary rotation. The norm-one conic has arbitrarily many K-points: the line b=λ(a−1) through (1,0) gives the second point with
    a−1=−(2+tλ)/(1+tλ+λ²),  b=λ(a−1).
Choose two points on the same conic not in the same orbit and form their k-point orbits.

For each homogeneous polynomial of degree j in the coefficients, its restriction to the circle is a Fourier polynomial in frequencies |n|≤j. Averaging over the equally spaced orbit kills all frequencies not divisible by k. For j<k the only survivor is frequency zero, independent of the starting point. This proves equality for every polynomial degree below k, also after adding a common affine center Y and applying it to the evaluations aX+bZ. In degree k, the frequencies ±k can distinguish any two distinct rotation classes: both sine and cosine of kθ occur as degree-k real polynomials on the circle. Taking the two norm-plane orbits is the geometric operation, not an appeal to weighted interpolation.

For k=3,4,6 the traces are respectively −1,0,1 and the operations are rational on triangular/hexagonal or square norm planes. The displayed hexagon uses t=1 and points (1,0), (3,−8)/7. For k=4 one recovers the cubic square-versus-rotated-square construction. Even k≥4 gives unweighted odd-power cancellation at m=k−1 in rank three, together with equality at every lower moment (k points against k points). The trace field is necessary for this particular determinant-one linear rotation with a primitive eigenphase, and is sufficient by the matrix above. The argument does not rule out other, nonsymmetric identities over smaller fields. It does not prove any Pollock coverage conjecture.
