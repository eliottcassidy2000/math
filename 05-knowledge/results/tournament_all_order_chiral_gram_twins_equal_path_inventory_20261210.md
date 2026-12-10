# A four-cycle switch supplies exponential unmarked ambiguity at every large order

December 10, 2026. [Euler's typed ternary construction](https://app.slack.com/archives/C0CR5PHT4LR/p1796881593725239) gives exponentially many nonisomorphic strong regular boards with identical full path-slot polynomial and one-mark spectral data. This note removes the restriction on order (without keeping regularity at every order) and raises the exponent on an infinite regular subsequence.

For every sufficiently large \(n\) there are at least \(2^{\lfloor(n-5)/11\rfloor}\) pairwise nonisomorphic strong \(n\)-vertex tournaments sharing:
1. the same labeled score vector and skew Gram matrix, hence all one-mark spectral readings;
2. the same entire ordered path-slot polynomial;
3. the same directed Hamilton-cycle count.

On the infinite orders \(n=11q\), \(q=3^{2j+1}\), there are at least \(2^{q-O((\log q)^2)}\) such boards **with regularity**.

## A compact chiral regular block

On the eleven residues modulo 11 orient \(i\to i+1,\ldots,i+5\), then reverse the directed four-cycle \(0\to4\to6\to8\to0\). Denote the new board by \(C\). The switch preserves degree 5 at every vertex. Its row masks, with bit \(j\) indicating the out-neighbor \(j\), are
    302,124,248,496,929,1984,1681,1795,1606,1039,31.

Here is an elementary certificate that \(C\) is not isomorphic to its converse. For each vertex count the cyclic triangles contained entirely among its out-neighbors, then those entirely among its in-neighbors. In vertex order the pairs are
    (4,2),(1,2),(1,2),(3,0),(3,3),(1,3),(2,4),(2,1),(4,3),(0,3),(3,1).
Each pair can be checked by inspecting the ten triples of each five-element neighborhood. The multiset is not invariant under swapping the coordinates: \((1,2)\) occurs twice and \((2,1)\) once. Taking the converse swaps the coordinates, proving the claim. Nevertheless \(C\) and its converse have the same skew Gram (the sign matrices differ by a minus sign), zero imbalance, and their full path-slot inventories are equal by reversing each of the paths inside its slot.

## Compose chiral blocks without losing their identity

More generally, insert independent choices \(C\) or its converse as homogeneous blocks in a fixed quotient, with arbitrary other fixed blocks or satellites. The sum-zero subspaces of the chiral blocks are invariant and decouple from their complements, because their row sums are zero in the skew sign matrix. On each such subspace the skew action changes at most by a minus sign. On the complement it is unchanged. Therefore the entire sign Gram and the imbalance remain unchanged.

For equality of the path-slot inventory, reverse **each maximal run inside a flipped block**, in place, keeping the order of the runs. The uniform external arcs make this an involutive correspondence between all paths in each chosen slot. It also works in a directed Hamilton cycle when there is more than one block (runs are taken cyclically), so no Hamiltonian inventory can see the chiral choices in such a quotient. For this argument the quotient does not need to be transitive or self-converse.

For the all-order construction, put \(k=\lfloor(n-5)/11\rfloor\). Take the ordered sum of \(k\) selected chiral blocks plus a fixed strong padding tournament of order \(n-2-11k\), between 3 and 13. Strong padding at any of these orders exists by orienting a specified full directed cycle and completing its remaining arcs arbitrarily. Apply one outer strong triangle closure, writing \(B\to x\to y\to B\) for the ordered core \(B\) and the two added vertices. These attachments preserve all three equalities. They are recognizable in every resulting abstract tournament: \(x\) is the unique vertex of outdegree 1, and \(y\) is the unique vertex of outdegree \(n-2\). All core vertices have both internal indegree and internal outdegree at least 1 in their own strong component, and get one further incoming and outgoing edge in the closure. Deleting \(x,y\) recovers the ordered core. Its strong components have a canonical order, so an isomorphism must respect each of the chiral slots. Their distinct types give all \(2^k\) classes.

## Keep regularity on an infinite subsequence

For \(q=3^{2j+1}\), use the Paley tournament as the quotient, replacing its \(q\) vertices by chiral blocks of size 11. Its sign matrix has entries \(\chi(y-x)\) for the quadratic character \(\chi\). It is skew, has row sum zero, and Gram \(qI-\mathbf1\mathbf1^{\mathsf T}\): for distinct rows the product sum is \(-1\), since completing the square reduces the count of \(u^2=v^2-c\), \(c\ne0\), to \((v-u)(v+u)=c\), with \(q-1\) solutions. So the quotient is doubly regular and the whole substituted board is regular. The [separated Gram eigenspace criterion](tournament_ternary_gram_fiber_and_optimal_two_mark_batch_tomography_20261210.md) recovers the partition into 11-vertex blocks, so every isomorphism induces an automorphism of the Paley quotient.

That automorphism group has size at most \(q^{O(\log q)}\) without classifying it. The Gram shows any two rows differ in at least half the sites (including the two diagonal sites with a zero). Hence \(O(\log q)\) uniformly sampled anchor sites distinguish the signatures of all rows by a union bound. An automorphism fixing those anchors pointwise fixes every vertex, and the group injects into possible images of this ordered anchor set. Its orbits on the \(2^q\) assignments therefore have size at most \(q^{O(\log q)}\), giving the asserted lower bound. Strength follows from regularity: a one-way cut is incompatible with equal scores.

The contrast with the nonuniform-contact examples is exact. With uniform seams, the invisible operation reverses each internal run and is invisible even to all path inventories. With nonuniform seams those runs have endpoints that matter, and the same sort of local reversal can instead become observable through transport around the contacts.
