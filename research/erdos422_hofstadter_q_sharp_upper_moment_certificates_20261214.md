# The sharp upper half of the Poisson(2) occupancy bracket

This complements the [odd-degree lower certificates and finite-cap refinement](https://github.com/eliottcassidy2000/math/commit/f4b3bce33393e4a461a602b86f05c49c27264f13) used in [Erdős #422](https://www.erdosproblems.com/422). The lower certificate counts holes tallied by a finite stop; the upper certificate measures how much even moment data leave undecided before the entirely separate late-first-hit question.

## Sharp upper certificate at every even order

Let C be any nonnegative integer-valued random variable with E binom(C,j)=2^j/j! through even order d≥2. Define V={0,…,d−2}∪{d,d+1} and

    U_d(x) = (x−1)…(x−d+2)(x−d)(x−d−1)/[(d−2)! d(d+1)].

The factors pair into adjacent integer roots, hence U_d≥0 at all positive integers and U_d(0)=1. The sharp maximum for P(C=0) is

    B_d = Σ_{i=0}^{d−2} (−2)^i/i! − 2^{d−1}/[(d+1)(d−2)!].

In particular d=2,4,6,8,10,12 give 1/3, 1/5, 1/7, 11/81, 67/495, 2771/20475.

For equality put mass 2^d/(d+1)! at d+1 and none at d. This matches binomial moments d−1 and d. On j=0,…,d−2 put

    w_j = (2^j/j!) [Σ_{i=0}^{k}(−2)^i/i! − (−1)^k 2^{k+1}/((k+3)k!)],
    k = d−2−j.

Indeed subtract the top atom from each prescribed moment and use triangular binomial inversion for the remaining moments. The correction uses Σ_{i=0}^k (−1)^i binom(d+1−j,i) = (−1)^k binom(d−j,k). The bracket at k=0,1,2,3,4 is 1/3,0,1/5,1/9,1/7. Odd partial sums starting at k=5 increase from 1/15 and the correction there is positive. Even partial sums from k=6 exceed e^(−2), while the subtractive term is decreasing and at k=6 is <1/50. Thus this is a probability law, and expectation of U_d equals its atom at zero. This also explains why the same node selection can play opposite roles at odd and even degree: the sign of the leftover linear factor and the parity of the lower block reverse the inequality.

## The next odd moment and the price of a true cap

Through moment d+1, without a cap, B_d is still the sharp supremum. With a cap K≥d+3 the maximum is exactly B_d−(d−1)2^d/[K(d+1)!]. To see the bound use (1−x/K)U_d(x). The degree-d extremizer has raw (d+1)-moment short of the target by 2^d (only its top atom contributes to the factorial moment). Thus E[C U_d(C)]=(d−1)2^d/(d+1)! at the target, and the displayed upper bound follows.

For equality let G(x)=∏_{v∈V}(x−v), put mass 2^d/G(K) at K, and change each w_v by −2^d/[(K−v)G'(v)]. Lagrange interpolation preserves moments 0 through d and the top atom supplies exactly the deficit in moment d+1. The zero weights at d and d−3 (the latter only if it exists) increase. At d+1 nonnegativity asks K−d−1≥2. At the other decreasing weights j, k=d−2−j is even; the required lower bounds on K−j are 2, 2, 4/9 for k=0,2,4 and <2 for k≥6, by the bracket bound >1/10 for even k≥6. The support only uses contact nodes of the capped majorant. Let K tend to infinity to prove the uncapped sharp supremum; it is not attained, since equality for U_d would force support on V and hence the unique degree-d contact law with the missing extra moment.

## Check on the finite Hofstadter Q trajectory

For Q(1)=Q(2)=1 and Q(n)=Q(n−Q(n−1))+Q(n−Q(n−2)), I checked that both parent indices lie in [1,n−1] through n=2^23. Tallying multiplicity in [2^20,2^21) gives the following histogram for occupancies 0 through 12 respectively:

    141826, 284356, 283703, 189031, 93984, 38106, 12629,
    3732, 957, 195, 51, 3, 3

Applying the polynomial directly to that histogram (equivalently using its first d exact moments) gives upper bounds 13.57385317%, 13.52677779%, 13.52558503% at degrees 8, 10, 12. Degree 12 has only one possible positive noncontact occupancy below the observed cap: 11. The exact excess over the observed 13.52558136% is (3/2^20)·(1/78) of the labels. This one-bin slack is a finite diagnostic, not a proof of a uniform cap, moment convergence, infinite legality, or survival of any of the holes. The atlas [stopped parent drift card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gauss-stopped-parent-drift-sparse-jump-cost.md) addresses a separate mechanism (actual ancestor routes).

Minimal replay: maintain a zero-indexed array with unused Q[0]. At each step compute and range-check the two indices above, set Q[n] to their value sum, and increment a band counter if in range. Count labels by counter value and compute Σ_c h_c U_d(c)/2^20 with integer numerator products. For the degree-12 denominator the resulting fraction before reduction is 80286699225600/593591323852800.
