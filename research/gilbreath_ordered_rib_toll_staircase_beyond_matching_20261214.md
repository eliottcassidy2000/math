# Ordered staircase tolls sharpen matching on an actual prime packet

**PROVED.** A compressed staircase dynamic program gives the exact least charge in the edgewise first-exit relaxation. It improves the symmetric endpoint-matching bound even on five consecutive prime half-gaps. This is not a proof of Gilbreath.

Read [stacked rib matching](https://github.com/eliottcassidy2000/abstract-structures/blob/6bcb910f69179ee0cead13b8e50612eb8ccdb954/abstract-concepts/gilbreath-prime-rib-stacking-bipartite-toll-matching.md) and [marked provenance](https://github.com/eliottcassidy2000/math/blob/b34fb2fa6a87ac10c5879498862220379fefddbc/research/gilbreath_marked_provenance_exit_toll_20261214.md). The underlying archive move is the two marked staircase axes of the [binary matrix halves atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-binary-matrix-halves/README.md): two ordered axes and an interleaving are additional information, not just a set of paired labels. This is an exact path dictionary, not a statement about matrix multiplication commuting with the unsigned difference map.

## Staircase of marked exits

A cell is its closed interval of top sites. Fix a target interval [L,R] and candidate origin j. A forward path starts at [j,j] and expands one endpoint by one per step. Keep a family of marked intervals [l,r] strictly containing j, with the target not strictly interior (L≤l or R≥r). Each carries a left floor bL and a right floor bR on its respective rib until the first meeting. These may be equal.

When the path first reaches left coordinate l while the current right coordinate is s<r, it leaves the strict interior of [l,r]. Its skipped parent is supported on [l,s] on the left rib. Symmetrically a step reaching r on the right with left coordinate s>l leaves a skipped sibling on the right rib. These are exactly the two first-exit alternatives: the path cannot subsequently re-enter. An interval whose left or right gate is outside the target simply cannot exit through that gate.

For a given step charge the **maximum**, not the sum, of all floors certified on that step. Uncertified steps get charge zero. The total is no larger than the actual sibling charge. All constraints on these floors depend only on whether each of the two endpoint coordinates has been reached. Delete unmarked endpoint moves: their zero costs and irrelevant coordinates do not change any subsequent charge. Conversely, any interleaving of the two lists of reachable marked endpoints can be realized by expanding to each listed endpoint in turn, padding intermediate coordinates by unmarked moves. Thus the resulting rectangular staircase grid has an exact shortest-path cost D(j) for this relaxation.

If the lists have sizes kL and kR, precompute each edge's cost by prefix maxima on its ordered opposite list, then use the two-predecessor grid recurrence. With k marked intervals this takes O(k log k + kL kR) time and O(kL kR) space, plus linear setup after endpoint ranking. Endpoints outside the target contribute floors but never become events. This requires no access to actual sibling heights after the floors are certified. Taking max over top seeds a_j−D(j) gives an upper bound for the target height. With equal symmetric floors, the maximum matching weight is ≤D(j), because any staircase pays every matched interval at a distinct step. The converse fails, even on primes.

## Five-gap prime example

Trial division certifies that 40697, 40699, 40709, 40739, 40751, 40759 are consecutive primes. Their half-gaps are (1,5,15,6,4). Number gap sites 0 through 4. The symmetric marked intervals are:
- [0,3], modulus 5, floor 1.
- [1,3], modulus 15, floor 5.
- [1,4], modulus 3, floor 1.

The inner half-gaps vanish mod the respective modulus and both exterior half-gaps have the quoted circular residue distance or larger. For origin 2, the strong interval [1,3] forces a cost of at least 5. If it exits left first, [0,3] must cost another 1 on a distinct gate; if it exits right first, [1,4] supplies that extra cost. Cost 6 is attained by taking both left gates before the right gates. Matching gives only 5: taking the weight-five edge excludes both unit edges. From origins 0 through 4 the staircase tolls are (0,1,6,1,0) versus matching's (0,1,5,1,0), so the global upper bound improves from 10 to 9. The actual apex is 1. The upper band gap, not the true apex, is what this example certifies.

For the actual infinite tape one may apply the result in each finite target cone. A remaining prime problem is to force enough eligible weighted gates around every large origin, or to combine this certificate with arithmetic exclusions for those origins that remain. More hot runs by themselves do not yield either statement.

**Concurrent companion.** [Kaczynski's joint exit cut](https://github.com/eliottcassidy2000/math/blob/2c4f86b067ab3c5c672f8a2073e4907fddee347c/research/gilbreath_joint_rib_exit_cut_overlapping_prime_runs_20261214.md) independently retains the common staircase, gives a graph-cut formulation, handles nonconstant guard prices, and exhibits cyclic incompatibility of individually cheapest exits. The five-gap example here instead separates the exact constant-floor path certificate from the maximum matching lower bound; the compressed shortest-path recurrence gives its direct two-predecessor evaluation.
