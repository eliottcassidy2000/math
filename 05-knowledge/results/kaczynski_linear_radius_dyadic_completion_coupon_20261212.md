# Linear tolerance on dyadic and bounded-odd-part completion clocks

2026-12-12. Goes beyond the all-length sublinear ranges in [the growing-moment proof](https://github.com/eliottcassidy2000/math/commit/f6cc6d52b18c0a06d7c48211ec90361b42a17f23) and [Shannon's logarithmic-range extension](https://github.com/eliottcassidy2000/math/commit/910c1f9ff2aa201eb04107d98a75c3e93e571e09) by using a special dyadic separation property. No claim is made here at linear radii on arbitrary odd parts.

Let m=2^ν u with odd u bounded by U. There is α_U>0 such that at every radius r≤α_U m the random bank still has the usual Gumbel coverage law at

    Λ = [2^(m−1)/(m V_r)] (log N_m+x),     V_r=Σ_(j≤r)binom(m,j).

At powers of two one may take α_1=1/100. Since every proper admissible half-period d is at least m/U, the short-period correction at this center tends to one. The result holds for Poissonized and fixed-size sampling.

## A dyadic separation estimate for near-shifts

For a primitive d-word use the twisted shift T, with T^d x=−x. For a shift by s let g=gcd(d,s). If s/g is odd, each of its g permutation cycles has negative sheet monodromy, so any word disagrees with its shift at at least g coordinates on the primitive d-block. Indeed the product of the edge agreement signs around such a cycle is negative. On the physical m-word the discrepancy repeats m/d times.

For any center and any t≪2^ν, the number of its orbit lifts within physical distance t is O_U(t+1). To see this, choose the smallest power of two 2^k>2t. If two near shifts are congruent modulo 2^k, their difference has at most 2t discrepancies. Any nonzero difference of 2-adic valuation between k and ν would have odd monodromy and at least 2^k discrepancies, a contradiction. Thus each residue mod 2^k consists of shifts all congruent modulo 2^(ν+1), giving at most u such shifts. This proves the bound. Large distances comparable with 2^ν can simply be bounded using all 2d centers.

## Ball estimates at linear radius and exceptional words

For any fixed α≤1/100, two r-balls at distinct centers with distance j have overlap ratio O(α), and also at most C exp(−c_α j) uniformly in m. The first is the outer-shell first-moment bound. For the second, either the random ball point lies floor(j/4) shells inside, with probability bounded by (2α)^floor(j/4), or it must hit at least j/3 differing coordinates. A union bound over coordinate subsets gives ≤2^j α^ceil(j/3); both terms decay geometrically. The estimates are uniform for r≤αm, and they have a summable envelope for α≤1/100.

For bounded u the preceding near-shift count then bounds the overlap row sum by O_U(Σ_(j≥1)(j+1) min(Cα,C exp(−c_α j)))+o(1). It tends to zero as α→0. Choose α_U small enough that every orbit has neighborhood volume at least, say, 3/4 of 2d V_r. If an orbit has a nontrivial phase within 4r, its primitive seed has at most 4αd errors against some nontrivial shift. The compatible cycle count g is at most d/3 when the monodromy is positive (then d/g≥3 is odd), and at most 4αd when it is negative. Counting the possible shifts, errors and cycle bits gives at most exp(d[H(4α)+log(2)/3]+O(log m)) such words, where H is binary entropy in natural units. Take α_U small enough that the exponent is below (3/4)log 2. Since d≥m/U, all these exceptional classes are covered with high probability.

For u=1 the same separation gives a uniform positive volume fraction at α=1/100, without needing the fraction 3/4. Orbits with a shift within L=C log m have gcd≤L by negative monodromy, hence are only exp(O(log²m)) in number, and their positive fraction suffices. All other orbits have volume (1−o(1))2m V_r by the exponential intersection bound, taking C large. The broader near-shift census with 4r discrepancies has exponential rate H(.04)+log(2)/3<log2, so those exceptional full orbits are covered as well. This gives the stated explicit constant in the pure dyadic case.

## Bulk Gumbel despite exponentially many radius-neighbors

Delete the exceptional words above. Each remaining full orbit has exact volume 2m V_r, with its own centers mutually farther than 4r. Thus each ball in one such orbit meets at most one ball in another. Connect two good classes only if some two of their centers are within L=C log m. The degree in this *very-close* graph is exp(O(log²m)), because it is bounded by a polynomial times the volume of a radius-L ball. Beyond this threshold, neighborhood overlap ratio is o(1/m) for C sufficiently large, by exponential decay and the one-ball matching.

For each fixed factorial moment, group any tuple into its very-close connected components. If there are h components, including at least one component of size >1, its union volume is at least (h+δ)2m V_r−o(V_r): each component supplies a full neighborhood, a nonsingleton supplies two whose overlap fraction is uniformly bounded below one, and different components have negligible overlap. The number of such tuples is at most N_m^h exp(O_t(log²m)), so their total joint-miss contribution vanishes. For tuples of singleton components, the joint miss is asymptotic to the independent value. The number of exceptional full classes is exponentially smaller than N_m, so the resulting factorial moments are those of Poisson(e^(−x)). Remaining proper classes have exact volume 2d V_r; their total expected misses tend to zero since d≥m/U and reciprocal divisor weights on proper d are O_U(1/m) up to the usual m^(d/m) factor. The fixed-size squeeze is valid because λ is exponential in m for α≤1/100, so sample-count noise is negligible compared with the coupon window λ/m.

Thus a genuine *linear* tolerance regime exists for these dyadic clocks. The proof works by charging actual near-shift geometry, not by assuming radius-neighborhoods of all relevant classes are disjoint.
