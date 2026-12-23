# Circular residue lifts: a common majorization cut

This improves the average bound in [nearest-volume cycle](https://github.com/eliottcassidy2000/math/commit/8d79da30d31dbbd15e4053f3b048ff1a377815c7) to a single simultaneously good phase.

Let u real residues a_0<=...<=a_(u-1) in [0,m), with a_(j+u)=a_j+m. Put w_j=a_j-mj/u, periodic of period u. Let wbar be its mean. Choose j so that the cyclic sequence w_(j+l)-wbar has all initial partial sums nonnegative. Such j exists: start immediately after a minimum of the ordinary cumulative sums of the centered sequence (total zero).

For the ordered lift b_l=a_(j+l), l=0,...,u-1, its centered entries are
 b_l-bbar = (m/u)(l-(u-1)/2) + w_(j+l)-wbar.
Thus every bottom-i sum is at least the corresponding sum for the centered equally spaced arithmetic progression of mesh m/u. Equivalently every top-i sum is at most i bbar + m i(u-i)/(2u). This is exact simultaneous majorization of the entire row by the regular spacing vector. Only cyclic rotation of the cut is needed, with all residues retained. The shift can be found by one linear scan, no search. The equispaced circle attains equality and shows sharpness for general real residues.

The earlier exact average of top-cut excess over the u phases follows because each initial partial sum of the centered w sequence has average zero. But the cycle lemma upgrades averaging to a common phase, not a separate best cut per i. On integer residues with u=m+1 this provides a genuine common near-balanced candidate within any full cycle of feasible volumes. A direct independent check found one simultaneously good phase in every histogram for m=3,...,9 and 100,000 random histograms at each m=10,11,12.

For the first-short-side mixed margin problem with B=m(m−1)/2 columns, activate zero-type columns first and one-type columns second as in the preceding note. At the central activation boundary every column is between 1 and m. If its volume phase is the common majorization cut, all Gale–Ryser inequalities pass: extreme i=1,m are box constraints and for 2<=i<=m-1, concave column slack is >=B min(i,u-i)/u >=m i(u-i)/(2u). This identifies the exact remaining synchronization issue: the common good rotation may not occur at the central boundary, where a different phase can lose up to m column activations. It is not yet a proof of the full mixed theorem; use actual slack to see whether a nearby common rotation still works.

This is a literal common direction behind the user's ordered gluing and previous phase-cut alignment tests, not merely equality of a pooled average. Roots inherited from central parity minimax, Cartesian shore activation and CRT-margin support; peer Fermat/Cauchy/Hadamard's recent flexible-only proof is an independent complementary boundary result.
