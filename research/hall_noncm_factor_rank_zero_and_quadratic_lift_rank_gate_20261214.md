# The aligned Hall factor has rational rank zero, and alignment forces quadratic twist rank

The [third elliptic factor of the same-point Hall curve](https://github.com/eliottcassidy2000/math/blob/f08eb4449351b9c55557d3b714ee29eb337d6903/research/hall_common_norm_lift_jacobian_and_quadratic_alignment_density_20261214.md) is E: y²=x³+6x+7. Its complete rational group is C₂. Moreover, for every everywhere-locally admissible imaginary quadratic field K=Q(sqrt(d)) other than Q(i), global alignment requires positive rank of the twist E^(d)(Q). This is a necessary condition, not a rank-to-alignment equivalence.

## Rank zero by the two-isogeny

Translate X=x+1, so E is y²=X(X²−3X+9). Its 2-isogenous partner is y²=X(X²+6X−27)=X(X+9)(X−3). In the [standard 2-isogeny descent](https://qk206.user.srcf.net/notes/elliptic_curves.pdf#page=60), the images of the squareclass map X (sending the origin to 1 and (0,0) to the class of the linear coefficient) have sizes with product 4·2^rank.

On E, X is nonnegative at real points, since the quadratic factor is everywhere positive. The prime-support test limits the classes to 1 and 3. Class 3 would give coprime integers u,v and an integer n with n²=3(u⁴−u²v²+v⁴). The parenthesis is 1 modulo 3 in every coprime case, impossible. Thus the image has size one. On the partner the four available classes ±1,±3 all occur: use the origin and its three rational 2-torsion points. This proves rank zero.

## Torsion over quadratic fields

The primes 5 and 7 are good. Their point counts are 4 and 8, respectively, so the counts over their quadratic residue fields are 32 and 64 (using Frobenius traces 2 and 0). Consequently every quadratic field has only 2-primary torsion: for any odd prime, at least one of the two reductions gives prime-to-residue-characteristic injectivity and has power-of-two order. More 2-torsion needs the splitting of X²−3X+9, i.e. Q(sqrt(-3)). A point of order four when (0,0) is the sole nonidentity 2-torsion must halve that point. The duplication formula X(2P)=(X(P)²−9)²/(4 y(P)²) forces X(P)=±3. The ordinate is then ±3sqrt(3) at X=3 or ±9sqrt(-1) at X=−3. This also shows E(Q)=C₂.

In the imaginary quadratic fields that pass the established local tests (2 ramified; 3 and 19 inert), the first two exceptional fields Q(sqrt(-3)) and Q(sqrt(3)) ramify at 3 and are excluded. The third, Q(i), passes the local tests. It has the explicit aligned point r=i,k=0,w=i, so the positive-rank gate is asserted only for the other everywhere-locally admissible fields.

## All other admissible fields

For a finite aligned point let z=r². The third quotient has coordinates x=−3/z−4, y=9(rkw)/z². A point with z≠0 maps to a finite point on E, and can map to (x,y)=(−1,0) only at z=−1, which needs i in K. The case z=0 likewise needs i since w²=−1. Points over r=∞ need both 3 and −3 square. Thus outside Q(i) an aligned point maps to a nontorsion point on E(K). Since E(Q) has rank zero, the plus/minus decomposition under quadratic conjugation makes the rank of E(K) exactly the rank of E^(d)(Q). The same-point problem therefore has a genuine global rank gate for every locally admissible field except Q(i). A positive rank on the twist does not by itself enforce the two remaining square conditions.
