# Tournament dictionary: opening a cycle is a metagraph generator

**PROVED** (pointwise transfer, joint limit, correlation constant);
**FINITE-EXACT** (all labelled tournaments through order six).
This is not a priority claim for either marginal normal limit; see
[Janson on random tournament Hamilton cycles](https://doi.org/10.1002/rsa.3240060209).

## 1. One exact operator creates the open path

Write H for the number of directed Hamilton paths, C for directed
Hamilton cycles counted modulo rotations, N=binom(n,2), and T^e for
reversal of arc e. For every tournament T of order n≥3,

    H(T) = (2n−N) C(T) + Σ_e C(T^e).

A cycle already present at T can be counted at exactly N−n flips,
namely those off the cycle. The new cycles in the sum correspond
bijectively to Hamilton paths at T whose closing arc is absent:
delete the new arc and remember the pair to be reversed. The number
of such paths is H(T)−nC(T), since opening any edge of a present
cycle yields a path with an already present closure. This proves
the identity including all quotient multiplicities and any loops.
The same proof for length ℓ≥3, summing paths on ℓ vertices and
cycles on ℓ vertices, replaces 2n by 2ℓ. It is not a formula for
C(T) given only the single number H(T).

On the orientation cube let D=(1/2)Σ_e(I−flip_e). This is the Walsh
degree operator, since flipping one bit in a Walsh support negates
its character. Write f=H/EH−1, g=C/EC−1, with EH=n!/2^(n−1)
and EC=(n−1)!/2^n. Then

    f=(I−D/n)g,       g_k=n f_k/(n−k) for each Walsh degree k<n.

Thus closing the path is an explicit linear filter on the
single-arc metagraph, with one blocked degree n. The degree-n
component of g is exactly the signed spanning-cycle support:
expanding the product around the cycle, the only support of n edges
is the entire cycle. It vanishes for odd n because the two coherent
orientations contribute opposite signs. For even n each undirected
Hamilton cycle contributes a coefficient of magnitude 2/(n−1)!,
giving variance 2/(n−1)! in the blocked degree. In particular the
blocked mode genuinely survives relabelling when n is even; its
coherent orbit sum is already invariant. The generator never sees
it, even when iterated. In the [earlier circuit dictionary](riemann_tournament_circuit_blind_cut_and_path_complete_20261211.md)
a cut erased every Eulerian packet; here a single concrete
degree causes the loss, for different reasons.

## 2. The first difference invisible to score has a non-Gaussian limit

For uniform labelled tournaments, let Z be standard normal. Then jointly

    ( sqrt(n/2) f,  (n²/2) [g−(n/(n−2)) f] )
                      → ( Z, Z²−1 ).

In particular the two standardized counts are almost perfectly
correlated, but their first residual after removing the common
score signal is not independent Gaussian noise. Quantitatively,

    Corr(H,C) = 1 − 2/n³ + o(n^(-3)).

To prove the assertions, put r_k=n/(n−k) and R=g−r_2 f. The
[even-forest Walsh ledger](riemann_tournament_hamilton_atom_stein_quotient_20261211.md)
gives ||f_(2m)||²=A_m≤(4/n)^m/m!. For degrees 2m≤n/2 the multiplier
|r_(2m)−r_2| is O(m/n); above n/2 it is at most 2n and the ledger
tail decays faster than any inverse power. The separate blocked
degree has the factorial variance just computed. Therefore

    || R − (r_4−r_2) f_4 ||_2 = O(n^(-5/2)),
    r_4−r_2 = 2n/((n−4)(n−2)).

Here and below the asymptotic formulas use n≥7. Let Q be the
variance-one wedge statistic and σ²=2(n−2)/(n(n−1)).
The [second-order score expansion](tournament_switch_walsh_path_forests_and_score_fluctuations_20261210.md)
gives f=σQ+(σ²/2)(Q²−1)+O_(L²)(n^(-3/2)).
As all degrees ≥6 of f together are O_(L²)(n^(-3/2)), this also
identifies f_4 to that same accuracy. It follows that the two
scaled coordinates equal Q and Q²−1 respectively plus terms
converging to zero in probability. The wedge Q converges to Z by
the [signed incidence estimate](riemann_tournament_hamilton_atom_stein_quotient_20261211.md).

For the constant in the correlation, A_2=2(n−4)² (n−4)!/n!
is asymptotic to 2/n². Thus Var R∼8/n⁴,
Cov(f,R)=O(n^-3) by the same multiplier estimate, and
Var f∼2/n. Orthogonally regress R on f: the removed variance
is O(n^-5), leaving 8/n⁴ to first order. Now g is a positive
multiple of f plus that orthogonal residual. Expanding
the reciprocal square root of 1 plus the variance ratio
yields the asserted 2/n³ deficit. This is a joint statement,
not merely the transfer of the two marginal normal limits.

## 3. Both orbit quotients retain even the covariance

The joint weak limit transfers by the previous total-variation
estimate. Transferring the covariance requires more care because
a normalized count is not uniformly bounded. For ordinary relabelling
let A(T) denote stabilizer size. In fact E(A−1)²=O(n^6 2^(-n)).
To see this, sum the simultaneous fixed fractions over ordered
pairs of nonidentity permutations. If they fix a tournament,
the group they generate has odd order (an involution would swap
an oriented pair). Let s≥3 be the number of vertices moved by at
least one of them. The N−binom(n−s,2) unordered pairs not fixed
pointwise each lie in a group orbit of odd size at least 3: a
setwise fixed pair would be fixed pointwise by an odd group.
Thus the joint fixed fraction is ≤2^(-s(n−1)/3). The number of
ordered pairs supported on s vertices is ≤binom(n,s)(s!)²≤n^(2s),
which gives the claimed estimate by summation.

For converse folding the same second-moment estimate holds for its
larger stabilizer. An ordered pair containing a signed reverser
has fixed fraction at most 2^(-(N−n/2)/2), since a reverser with
at least two fixed vertices is impossible and otherwise at most
n/2 unordered pairs are setwise fixed. There are at most (2n!)²
such ordered pairs, negligible. A uniform orbit law tilts the
labelled law by stabilizer size as before. Cauchy–Schwarz now controls
the shift of any expectation with polynomial L2 norm exponentially.
In particular f,g have polynomial L4 norms: apply
[Bonami hypercontractivity](https://www.numdam.org/item/?id=AIF_1970__20_2_335_0/)
degree by degree to the factorial ledger and r_k≤n; the blocked
cycle layer costs at most 3^(n/2) sqrt(2/(n−1)!). This applies to
f,g,f²,fg,g², enough to transfer both the covariance asymptotic
and the 2/n³ correlation deficit. The distinction is relevant
for any global invariant whose extreme orbit weights differ.

**Finite replay.** Enumerate all orientations n=3,4,5,6, compute H
from vertex permutations and C from vertex permutations starting
at vertex 0 (to remove rotations), and compare the pointwise identity
using XOR on each orientation bit. The exhaustive counts of checked
orientations are 8, 64, 1024 and 32768, with no exceptions.
