# Exact online reserve for tournament signs in difference triangles

[Hadamard's orientation chart](https://github.com/eliottcassidy2000/math/commit/016cac072c182f0bdf3e8907b5650488a0b9dc78) assigns a tournament edge to each strict comparison. [His finite-horizon construction](https://github.com/eliottcassidy2000/math/commit/65f31d3e1c2ed448daaec478da3466f4a59b3f38) gives a large sufficient reserve, and infinite descent rules out infinite reserve. The exact positive-integer reserve is below. This concerns comparison signs, not numbers of tournament Hamilton paths or occurrence in prime gaps.

Fix a positive integer triangle with n raw entries and right boundary c=(c_0,…,c_(n−1)). At each append an adversary specifies every new comparison sign and the residue of the new raw entry modulo M≥1. The raw entries already placed cannot change. Let t be the requested remaining number of steps.

## Exact reserve inequalities

Set F_0(0)=1, F_0(d)=0 for d>0, and for t≥1 let F_t(d)=binom(t+d−1,d). Define B_0(m)=1 for m≥1, A_t=B_t(1), and
```
B_t(m) = B_(t−1)(m+1) + F_t(m) (A_(t−1)+M−1).
```
A triangle permits **every** t-step adaptive continuation iff, at each depth j=0,…,n−1,
```
c_j ≥ B_t(n−j) + Σ_(j<k<n) F_t(k−j)c_k.                 (★)
```
At t=1 this gives the sharp one-step bound c_j≥1+M+Σ_(k>j)c_k. At later horizons it also detects exactly when an already-chosen realization fails, not merely that some realization exists.

**Proof.** The new boundary is given backwards by d_n=y, d_j=c_j+σ_j d_(j+1), where σ_j is the new comparison of d_j with c_j in a fixed sign convention. Positivity of these numbers is exactly what is needed on the new right edge. The requested residue of d_0 fixes one residue class of y, because d_0 is affine in y with slope ±1. The base case t=0 is positivity only.

Inductively the child must have d_n≥A_(t−1). In any requested class the smallest eligible y is between A_(t−1) and A_(t−1)+M−1. For a child inequality at depth j, the worst signs are σ_j=−1 and every deeper σ=+1: this both subtracts the largest d_(j+1) from c_j and maximizes every later entry with positive weight. Once all child heights are positive, each d_k is bounded above by c_k+…+c_(n−1)+y. The coefficient of c_(j+d) in the worst right side is
```
1 + F_(t−1)(1)+⋯+F_(t−1)(d) = F_t(d).
```
The coefficient of y is F_t(n−j). For necessity choose these worst signs at the tested depth and the residue forcing y≥A_(t−1)+M−1. Any successful strategy must satisfy that child inequality and hence (★). For sufficiency choose the least y≥A_(t−1) in the required residue. Start at the deepest child entry and work upwards. At each depth the established deeper positive values obey the stated upper bounds, and (★) gives the child inequality there, hence positivity too. The child is ready for t−1 arbitrary further steps. This proves both directions without switching old numerical realizations.

## Ordered Bell growth of the minimum initial apex

The exact minimum *starting from one existing entry* is A_t. Unrolling the B recurrence gives
```
A_t = 1 + Σ_(0≤j<t) binom(t,j)(A_j+M−1),   A_0=1.
```
Put R_t=A_t+M−1. Then its exponential generating function is M exp(z)/(2−exp(z)), by the binomial convolution. The ordered Bell numbers Fub_t count ordered partitions of a labeled t-set into nonempty blocks: a sequence of nonempty blocks has generating function 1/(2−exp(z)). Comparing gives
```
A_t = 2M Fub_t − M + 1  (t≥1).
```
For M=1 the thresholds for t=0,…,6 are 1,2,6,26,150,1082,9366. For a prescribed residue of the original lone entry, round A_t up to that residue. The dominant pole at log 2 gives A_t ∼ M·t!/(log 2)^(t+1), since the next poles are at log 2±2πi. Thus the exact finite lower bound is factorial in the horizon, much stronger than the one-unit-per-step apex descent. For orientation diagrams on a larger given old set, (★) is a test on its already-realized right boundary, not an assertion that a prescribed old chart can realize every coordinatewise-minimal reserve vector.

Direct small minimax checks agreed in 10,146 cases: M=1,2,3, boundaries of lengths at most three with entries 1,…,10 and horizons through two, plus each single-entry threshold through horizon three. For a branch with a negative sign, positivity bounds y by the sum of old entries; the all-plus branch uses the smallest required residue representative above the child apex threshold because its non-deepest child reserve margins do not increase with y. The check is independent of the factorial asymptotic.

**Archive draws:** [Online dyadic tournament extraction](https://github.com/eliottcassidy2000/math/commit/42a2841d1b93a9f41655fb2cd68924393e5dae28) shares the need for a genuinely frozen prefix and not a final reconstruction. [The March ordered-partition Sigma formula](https://github.com/eliottcassidy2000/math/commit/38b465337b9b8c338e918c6d250599d6152c5275) uses a different partition statistic but motivated reading the convolution as ordered blocks. [The September Spitzer convolution](https://github.com/eliottcassidy2000/math/commit/34f74a5204ad81a434c68fbabb25375e0017ffd8) distinguishes an exact recursion from the asymptotic it licenses. No archive analogy is a proof input.
