# The next coefficient below the binary permanent reads the two shore score vectors

Continue the [vertex-optimal homogeneous moment probe](https://github.com/eliottcassidy2000/math/blob/43dbe4dd01084c9c3684d8c627b060c53199cc0e/research/hadamard-chan-pak-optimal-moment-probe-binary-permanent.md). Give j new sinks and j new sources uniform contacts to the old tournament, and choose the identity binary matrix of sink-to-source arcs: sink a beats source a and is beaten by every other source. The coefficient of the top ordered path-cover moment P_(j+1) stays j!. Here is the exact coefficient of P_j:
```
c_j = (j+1)j! + (j−1)! sum_{a=1}^j (1+d_T^+(a))(1+d_S^−(a)),
```
where T is the tournament among the new sinks and S among the new sources. In particular the lower moment can be tuned without changing the matching top moment. For j=2 its two extremes are 10 and 11; for j=3 they are 44 and 52.

## A polynomial reads every moment

Fix a permutation w of the new vertices. For each of its consecutive pairs (a,b), use the polynomial factor
```
[actual arc a→b] + x [a is a source and b is a sink].
```
Append a factor (1+x) at the start if w starts with a sink and at the end if w ends with a source. Sum the products over all permutations. Then the coefficient of x^r counts the placements of any particular ordered r-cover of the old tournament into this probe, so gives the coefficient of P_r. Indeed an x inserts one nonempty old path at that slot; an unchosen interior slot needs the actual new-to-new arc. No two old paths can go in the same slot since consecutive old vertices would be one run. This formula works for every binary cross matrix, not only identity.

## Extract the next coefficient at the identity matrix

Call a consecutive sink-to-source transition a matched domino; when it is not between matched labels the product vanishes, since that transition cannot hold an old run. The number of possible x slots is exactly one plus the number of consecutive sink-to-source transitions, by the difference of the two type-transition counts and the endpoint convention.

For c_j only permutations with j or j−1 dominoes contribute. If there are j, the matching forces an alternating concatenation of all j distinct dominoes. There are j! orders and j+1 possible insertion slots. Choosing j of those slots is always legal: any unused interior source-to-sink arc joins different matching labels and is physically present, and endpoints need no physical arc. This gives (j+1)j!.

With j−1 dominoes, the unmatched sink and source have the same label a. Order the other dominoes in (j−1)! ways. Place the lone source either before all dominoes, or after a domino whose source beats source a: 1+d_S^−(a) choices. Independently place the lone sink either after all dominoes, or before a domino whose sink is beaten by sink a: 1+d_T^+(a) choices. If those choices use the same gap, place the lone source first, then the lone sink; the reverse order would create the missing j-th domino. All j insertion slots must be used in this case, so every source-to-sink transition (even at the shared label) is valid through an old run. This yields the second term.

## Sharp range endpoints

The shifted score vectors are majorized by (1,2,...,j). Indeed a subset of k vertices has total outdegree at most k(j−k)+binom(k,2), the top-k transitive sum; the same holds for indegrees. Rearrangement and summation by parts show that the dot product is maximized by aligned transitive scores and minimized by opposed transitive scores. Explicitly,
```
(j+1)j!+(j−1)! j(j+1)(j+2)/6 <= c_j
                                      <= (j+1)j!+(j−1)! j(j+1)(2j+1)/6.
```
Both endpoints are attained by suitable orientation of the two shores. This prices exact tuning of one lower read, not the absolute Chan–Pak count spectrum.

## Every intermediate lattice point, with exact multiplicity

Fix the source shore transitive with shifted indegrees X_i=i. On the sink shore, an edge between labels a<b contributes a if a is its tail, and b if b is its tail, to the dot product. The fixed sum of the X_i contributes separately. Reversing this one labeled edge from the all-forward baseline adds b−a; the orientations of distinct sink edges are independent. Thus the increment generating polynomial, in units of (j−1)! of c_j, is exactly
```
product_(d=1..j−1) (1+x^d)^(j−d).
```
Its support is the whole integer interval from 0 to j(j+1)(j−1)/6: start with the j−1 copies of step one, then add each larger step d, which is at most one more than the already filled maximum. Therefore **every lattice point between the stated endpoints occurs**, and the coefficient above gives its exact number of labeled sink-shore orientations for this fixed source shore. This is a literal Ferrers profile of the distance multiplicities j−d. Keeping the binary cross matrix fixed makes the top moment identical throughout this lower-count bank; coefficients below P_j can still vary.
