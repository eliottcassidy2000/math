# How far a one-site even-clock move propagates

Let m=2k≥4, N=2^m−1 and B=2^k. Consider two perfect progression packings on one even Mersenne doubling clock whose indicator in a named layer differs by replacing a single site p with q. Let x=q−p mod N and let |y|_N be the distance from y to zero around the shorter arc of Z/N.

**Exact cost.** The number of old progressions replaced, counting all layers, is

    C(x) = sum_{r=0}^{m−1} min(2^r,N−2^r, |2^r x|_N).

The right side makes sense without assuming the one-site move is feasible. Its unique minimizing separations are x=±B, with value 2B−2. This formal minimum is attained by actual perfect packings whenever k is odd. At m=4 it is not attained; the actual one-site minimum is 8. Feasibility of the formal minimum for k≥4 even is not asserted.

## Sliding-window difference

Use [Cauchy's even-clock window criterion](https://github.com/eliottcassidy2000/math/blob/86468fbd4b6412726a03765598db22bb8db2e37a/research/cauchy-even-mersenne-full-packings-dyadic-window-criterion.md). After r backward steps, the change in the layer is a signed difference of two indicator intervals of length 2^r, in coordinates obtained by dividing by the stride 2^(m−r). Those intervals start at separation 2^r x mod N. The number of points in the first but not the second equals the minimum of their length, their complementary length, and their shorter separation. This follows by taking complements if the length exceeds N/2: for length at most N/2, shorter separation either leaves one overlap of length equal to length minus separation, or leaves no overlap. The alternating sign in the recurrence interchanges the positive and negative parts but does not change their equal sizes. For actual perfect packings these are exactly the additions and removals.

## Locate the minimum without listing all separations

For x=B, the r<k terms are 2^r, and the r≥k terms are 2^(r−k), including the last layer. Their sum is 2B−2; x=−B gives the same.

Suppose k≥3 and C(x)≤2B−2. The window length and complementary length both exceed 2B−2 in every r≥k+1 layer. Hence the contribution there is exactly δ_r=|2^r x|_N, with δ_r≤2B−2. Such δ_r double without folding until the last layer, because 2(2B−2)<N/2 for B≥8. Writing a=δ_(k+1), these layers cost a(B/2−1), so 1≤a≤4. Since 2^(k+1) has inverse B/2 modulo N, this leaves only x=±aB/2.

* At a=1 the k−1 and k layers cost B/2 and B. Adding the tail B/2−1 already exceeds 2B−2.
* At a=3 the k layer costs B, and adding the tail 3(B/2−1) exceeds 2B−2.
* At a=4 the tail costs 2B−4; the first two layers cost 1 and 2, already exceeding 2B−2.
* At a=2 the separation is exactly ±B as desired.

For k=2 the same sum for x=1,…,7 is 14,8,12,6,12,10,8; symmetry supplies x=8,…,14. Thus the formal minimum is 6 at ±4. For odd k≥3, moving the endpoint from 0 to B is feasible by the odd-position binary-submask law in the linked criterion: the single set bit of B has position k, hence is permitted. This gives the exact one-site minimum for m≡2 mod 4.

## Feasibility and replay

[Heraclitus's independent trade-metric study](https://github.com/eliottcassidy2000/math/blob/4ae95a1a3e48c90395a17e9ea188f10ae7678bdb/research/heraclitus-even-mersenne-empty-leave-trade-distance.md) allows arbitrary mask changes; the minimum here is over single replacements in a specified layer only.

On the 15-clock, testing all C(15,5)=3,003 seeds against the three window families gives 48 perfect packings. Among these there are 90 unordered pairs differing by one seed replacement: the histogram of full costs is 60 at cost 8, 15 at cost 10, 15 at cost 12. This is reproducible by comparing two masks with XOR weight two and then using C(x) at their two differing sites. Thus best formal overlap and best admissible trade differ even on the first board. The formal minimizer was also checked over every displacement for every even m from 4 through 16.

The [odd-clock physical repair calculation](https://github.com/eliottcassidy2000/math/blob/ba3ce61c6e9a27dc20f84b9f87ea64fac4040cf3/research/erdos-mersenne-physical-repair-cover-trivial-monodromy.md) keeps a closed sequence of leave moves; this even-clock calculation instead fixes the empty leave and measures an interior change. The shared feature is measuring the actual shifted overlap, not only the size of the initial edit. These are finite packing results, not a Gilbreath or Collatz proof.
