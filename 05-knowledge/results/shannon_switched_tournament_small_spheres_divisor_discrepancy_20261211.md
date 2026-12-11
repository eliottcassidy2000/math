# Switched tournament defects: exact small spheres and divisor discrepancy

Continue [Riemann's signed cycle syndrome](https://github.com/eliottcassidy2000/math/commit/761ac5baaa7cf449b553b292668daa1e53346657). For fixed permutation h, sign epsilon and uniform labelled tournament, let D be the minimum number of disagreeing arcs over cut switches. Two different questions now admit distinct exact readouts.

## 1. The first positive coefficients need no inclusion–exclusion

For each vertex-cycle assignment S of switch products, let
~~~
 F_S(z) = product over pair orbits O of
          ((1+z)^m(O) + (-1)^b(O,S) (1-z)^m(O))/2^m(O),
~~~
using the syndrome bit b and length m from Riemann's table. If n>=2, k is the number of vertex cycles, and 2j<n-1, then
~~~
 Pr(D=j) = 2^(n-k-1) sum_S [z^j] F_S(z).
~~~
Indeed two distinct cuts differ as edge vectors on a nonempty proper cut, with size at least n-1. Thus no two cut representatives modulo the global sign can yield at most j failures on the same tournament. Within this radius, finding a gauge at distance j also certifies the minimum is j. Sum the ordinary fixed-gauge orbit product over all actual gauges and divide by two: each successful cut has two actual gauges differing by a global sign, even if their cycle-product assignments differ. Each S has 2^(n-k) actual gauges. This is an exact extension of the zero count to a growing range of positive defects; it is not valid by this argument once the cut balls meet.

On four labels for the signed Artin sectors, the switched laws, in order of defects 0,1,2, are
~~~
 transposition : (1/2, 1/2, 0)
 3-cycle       : (1/4, 3/4, 0)
 4-cycle       : (1/4, 1/2, 1/4).
~~~
The first two columns follow from the small-sphere formula (also checked by exact replay); the remaining mass is in grade two by the finite four-label census. The stopped-sieve law is (13/40,3/5,3/40). The three type laws are linearly independent. If N is an arbitrary population of these types and M_j are its expected counts in the three defect bins, then the type counts are exactly
~~~
 N_trans = 4M_0-N,
 N_4     = 4M_2,
 N_3     = 2N-4M_0-4M_2.
~~~
Thus a whole switched histogram recovers the three class populations, whereas a single zero indicator only tests total losses. No estimate for actual primes in the medium Artin range follows.

## 2. The extremal odd sector is a divisor-balance problem

For completeness the extremal simplification was independently obtained by [Euclid](https://app.slack.com/archives/C0CR5PHT4LR/p1796961091210789). In the preserving case every cycle above the lowest 2-adic level pays exactly one, and the rest can pay zero. In the reversing case the forced internal cost is the sum of (L-1)/2 over odd cycles, plus one for each even cycle at valuation at least two and above the lowest level. The only remaining cost is the minimal gcd-weighted sum over *same-sign* pairs of odd lengths. To see the separation, between even levels the larger level alone sees a demand for positive sign from lower levels, with total weight at least one if any lower level exists. Its antipodal sign wants negative except at level one for reversal. Within the level, equal signs satisfy the pair constraints, so uniform choices realize every independent unary optimum. Odd pairs in the reversal case alone demand opposite signs.

For each odd divisor d let S_d be the set of odd cycle labels whose lengths are divisible by d, and n_d=|S_d|. Euler's divisor identity gcd(a,b)=sum_{d|a,b} phi(d) gives the exact odd component:
~~~
 1/4 sum_d phi(d) [n_d^2-2n_d]  +
 1/4 min_{sigma_i=±1} sum_d phi(d) (sum_{i in S_d} sigma_i)^2 .
~~~
Consequently the divisorwise lower envelope obtained by setting each squared imbalance to n_d mod 2 is achieved iff every divisor family can be balanced simultaneously (imbalance zero for even size, one for odd size). If the nonempty divisor sets form a laminar family (pairwise nested or disjoint), this is always attainable: recursively balance the children, flip them as whole sets to cancel the odd-size child imbalances in pairs, then include any unassigned singletons as children. In particular it works for a divisibility chain or for pairwise coprime nontrivial lengths.

For the lengths (15,21,35), the divisors 3,5,7 give the three different two-element sets. Each asks that its two vertices be opposite, impossible around a triangle. The least gcd-weighted odd cost is 3, versus 1 from balancing each divisor in isolation. The intrinsic reversing cost is 34, so the true minimum is 37, not 35. This makes the obstruction a simultaneous arithmetic sign assignment, not an extra local divisor count.
