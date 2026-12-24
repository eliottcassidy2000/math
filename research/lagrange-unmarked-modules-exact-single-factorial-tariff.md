# One factorial is the exact full unmarked module tariff

The [triangle probe with homogeneous outside chains](https://github.com/eliottcassidy2000/each-problem/commit/8bc401235794cf69119f410aea85fa4480d74f64) has leading pivot ((j-1)!)² while the [repeated singleton-gate observer](https://github.com/eliottcassidy2000/each-problem/commit/c2a1a9969a025987dd15a16f0617684dd1e3dd7a) has a different fixed-gate tariff. Allowing all unmarked module contexts leads to the exact smaller diagonal (j-1)! in the ordered no-empty-cover coordinates B_j.

## Every context pays one factorial

Fix an outside tournament with a distinguished site replaced by module X. A Hamilton path collapses to a skeleton with j placeholders for the j nonempty X runs. Between any two consecutive placeholders is a nonempty excursion of named outside sites. There are exactly j-1 such interior excursions; there may also be an initial and a terminal outside segment. Every permutation of the j-1 excursions is legal: each leaves and reenters the same uniform module, and the endpoints of the initial and terminal segments are untouched. The action is free since excursions are nonempty and use disjoint named sites. Thus the coefficient of B_j in every unmarked context is divisible by (j-1)!.

## A triangular physical bank attains the tariff

For desired top visit count r+1, use r outgoing neighbors Y_1,...,Y_r of the module and r incoming neighbors Z_1,...,Z_r. Orient Y_i -> Z_j iff i<=j. Orient edges inside either outside shore arbitrarily. Each interior excursion must begin in Y and end in Z, requiring at least two sites. Thus a skeleton has at most r+1 visits. At the maximum all excursions have length exactly two, there are no exterior end segments, and the Y -> Z matching is perfect. The triangular chart has a unique perfect matching (the diagonal): the last Y has only the last Z, and repeat. Ordering those r named excursions gives exactly r! maximum-visit skeletons. The r=0 context is the undecorated module.

Take r=0,...,n-1. The observation matrix divided columnwise by (j-1)! is unit lower triangular over the integers. Its Smith diagonal is (j-1)! since they divide their successors. In particular the complete all-context bank modulo m is exactly equivalent to knowing (j-1)! B_j mod m for each j. The same finite physical bank suffices. This statement holds for actual module profiles as an equivalence criterion and is a sharp full-rank statement for the formal independent cover coordinates. It is not a claim that arbitrary formal cover profiles are realizable.

For parity-restricted integer polynomial coordinates, substitute B_j=Delta^j P(0) before reducing. This gives a finite exact matrix for every prime power. The parity-restricted Smith factors of the all-context bank are a separate question; the present diagonal is for the ordered-cover coordinates, not for the parity coefficient basis.
