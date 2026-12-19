# Exact universal prime-power return for maximal Gilbreath appends

[Hilbert's maximal safe update](https://github.com/eliottcassidy2000/math/blob/cebf8e468e2f845d2bf043c214ef633ace16c62c/research/gilbreath-prime-two-maximal-safe-append-and-interval-propagation.md) always passes the complete interval to the next edge. Its modular composite witness uses one sufficient time. Here the least **common** return time is exact: for an odd prime p, exponent a≥1 and old edge length n≥1,
```
T(n,p^a) = p^(a+floor(log_p n)) ord_p(2).
```
A positive time t returns the marked endpoint modulo p^a for every complete length-n edge iff it is a multiple of T. This says nothing about the least return time for one particular edge, which can be earlier. It concerns the all-maximal synthetic continuation, not actual prime gaps.

Using Hilbert's notation, let C encode the reversed old edge, F=1/(1−2z). The displacement after t steps divided by 2 is
```
2^n (2^t−1) + [z^n](C−F) ((1−z)^(−t)−1).
```
All complete edges include the zero edge and each single-cell unit edge (regardless of where the unit lies). Comparing the value on those edges forces the coefficient of z^j in (1−z)^(−t)−1 to vanish modulo p^a for every 1≤j≤n. These conditions also suffice to kill the whole bracket even for noncomplete starting polynomials. The remaining term vanishes iff 2^t≡1 mod p^a, since p is odd. Thus common return really requires both the Pascal layer and the doubling layer to return.

For the Pascal layer put s=v_p(t), r=floor(log_p n). If s≥a+r, the identity
```
binom(t+j−1,j) = (t/j) binom(t+j−1,j−1)
```
shows divisibility by p^a for all j≤n. Conversely take j=p^min(s,r). For every 1≤i<j the valuation of t+i equals that of i; the product expression for binom(t+j−1,j−1) is therefore a unit. The j-th coefficient has valuation s−min(s,r), which is less than a whenever s<a+r. Hence the exact Pascal requirement is p^(a+r)|t. The doubling layer requires ord_p(2)|t even modulo p; conversely multiplying ord_p(2) by p^(a−1) suffices modulo p^a by repeated binomial lifting. Since ord_p(2) is coprime to p, combining the two requirements gives T exactly.

For checks, the least common times for (n,p,a)=(8,3,2),(9,3,2),(10,11,1),(11,11,1) are respectively 54,162,110,1210. The jumps are precisely at the prime-power depth thresholds. Direct finite replay: enumerate t up to T; check the binomial coefficients by starting at 1 and multiplying successively by (t+j−1)/j in exact integer arithmetic, and check 2^t modulo p^a. Comparing single-cell tests with the zero edge explains why the first failed coefficient precludes a *universal* return even if individual marked endpoints happened to coincide.

The [local winding](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/local-update-global-read/archive-notes.md) lens separates the doubling clock from the integral Pascal layer. [Shared multiscale probes](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/shared-witness-multiscale-probes/archive-notes.md) here uses the zero and single-cell edges against the same endpoint formula. [Same-address descent](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/same-address-descent/archive-notes.md) distinguishes an exact common residue return from a collision for one seed, and either from a step on the consecutive-prime tape.
