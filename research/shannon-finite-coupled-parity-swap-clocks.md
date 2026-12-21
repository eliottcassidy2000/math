# Coupled finite parity clocks: the missing half-step is an exact recurrence

Continue [the characteristic-two swap register](./shannon-characteristic-two-swap-gluings-even-odd-bernoulli-legs.md). Let u=1/q and let A_m(z) be the unnormalized bilinear defect polynomial divided by its defect-zero weight:
A_m(z)=Σ_{d=0}^m z^d ∏_{j=1}^d (1−u^{m-j+1})u^{2j}/(1−u^{2j}).
Then the quadratic defect polynomial is B_m(z)=A_m(z/u). The dot-product defect polynomial, with the same overall scaling as B_m, is
D_m(z)=[B_m(z)−u^m A_m(z)]/(1−u^{2m}).
This is exact by W''_r/W'_r=(q^{2m}−q^r)/(q^{2m}−1), with r=m−d. Thus subtract the shared even-leg component at the common half-depth before normalizing. All coefficients remain nonnegative.

The coefficient recursion gives the precise coupled scale laws
A_m(z)=(1+u²z)A_m(u²z)−u^{m+2}z B_m(u²z),
B_m(z)=(1+uz)B_m(u²z)−u^{m+1}z A_m(z).
Proof: consecutive coefficients a_d satisfy (1−u^{2d})a_d=u^{2d}(1−u^{m-d+1})a_(d−1), and both equations follow by summing. In the first equation note B_m(u²z)=A_m(uz). These are finite polynomial identities, so computing either parity rail in isolation loses precisely the other rail's term. The common q² scale and the cross q shift have the same pattern as the naturals-with-halves synchronized fold, though these are generating functions rather than an integer lattice isometry.

For the infinite functions A(z)=∏_{j≥1}(1+zu^{2j}), B(z)=∏_{j≥1}(1+zu^{2j−1}), one obtains the sharp first finite-size corrections:
A_m(z)=A(z)−u^{m+1}/(1−u)[B(z)−A(z)]+O_u(u^{2m}),
B_m(z)=B(z)−u^{m+1}/(1−u)[(1+z)A(z)−B(z)]+O_u(u^{2m}).
The errors here are in coefficient l1 for |z|≤1. Indeed expand the finite product ∏_{j≤d}(1−u^{m-j+1}): its first elementary symmetric sum is u^{m+1}(u^{−d}−1)/(1−u) and its remaining error bounded by half the square of that sum. The limiting coefficient weights have all exponential moments, and the missing d>m tail is O(u^{2m}). For B_m the same argument uses the odd weights; A(z/u²)=(1+z)A(z).

The first finite correction on the even leg is literally the *odd minus even* clock; the correction on the odd leg is the *even plus index-zero bit minus odd* clock. Together with D_m, the exact overlap term u^m A_m determines the nonalternating shore read.

This is a finite scaling/gluing identity, not an arithmetic height estimate. It gives an explicit recursively coupled pair of functions which retains the hidden mixed coordinate, without invoking independence at finite depth.
