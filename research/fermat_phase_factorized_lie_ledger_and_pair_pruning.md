# Factor a noisy Fermat phase state before taking its distance bound

The [20-read strategy on the original 31 slots](https://github.com/eliottcassidy2000/math/commit/5f1f16b8c3f3e43eca69ae608d954a940086eb63) keeps lists of whole compatible phases. We give an exact smaller state and an exact distance rejection test that never forms those lists. This does not decide the open depth-19 search and is not a primality test.

The state space is the compatible product of a phase a modulo 1260 and a phase b modulo 64, with a≡b modulo four. A comparison at one prime reads a bit of only its own phase. The raw code is the concatenation of its two local words, and is injective on the 20,160 compatible pairs. Use the actual fixed inventory of twenty-one plus ten slots.

## Four local cosets and a shared lie budget

For any transcript split its queried slots and reported bits by prime. Each local phase has one exact disagreement cost, namely its Hamming distance to that prime's reports. Let A_(r,i) and B_(r,j) be the local phase lists at residue r and costs i,j. Discard local costs exceeding the total allowed s. The viable global phases are exactly the compatible products with i+j≤s; the least error cost of such a phase is i+j. Thus there is no need to distribute the same lie independently to both probes. The local slot masks and local reported bits determine the state independently of the interleaving of the two probes. The local phases can be reused across all global pairings.

For s=1 the zero- and one-debit counts are
```
Z = Σ_r |A_(r,0)|·|B_(r,0)|,
O = Σ_r [|A_(r,1)|·|B_(r,0)| + |A_(r,0)|·|B_(r,1)|].
```
A query only repartitions the two local cost layers on its own side. Each child volume can therefore be found by a four-term convolution of local counts, without scanning all CRT phases. More generally the number of global phases of cost k is the summed coefficient of z^k in the four products of the local cost-count polynomials. This is a direct product decoder state with a shared budget, not two separate one-lie decoders.

## Exact rejection based on unread distances

For two local buckets U,V at the same prime, store two numbers: d(U,V), the smallest Hamming distance on the unread slots over all pairs in U×V, and d≠(U,V), the smallest over *distinct local phases*. The minimum of an empty collection is infinity. For two global buckets (A,B) and (A',B') indexed by compatible residues and local error costs, the minimum **distinct-global-phase** distance is exactly
```
min( d≠(A,A') + d(B,B'),   d(A,A') + d≠(B,B') ).
```
Distinctness requires one differing coordinate, and after choosing which coordinate it is, the two minimizations are independent. The residue restriction does not couple the minimizations further, because both global buckets already specify their residue.

If the two global costs are c,c', completion without rereading is impossible when this distinct distance is less than 2s+1−c−c': even exposing every unread bit has a common completion within the two remaining lie budgets. Conversely this calculation finds *exactly* whether the unread-distance rejection rule fires, not whether a prefix can finish within a specified depth. Omitting d≠ would incorrectly compare a phase to itself whenever buckets coincide. For one lie the three thresholds are 3,2,1 as in the 20-read proof. Repeated queries, if allowed, need a different remaining-read lower bound; this pruning statement concerns the no-reread inventory.

## Replay and scope

The [exact replay](../04-computation/fermat_phase_factorized_pair_pruning.js) checks both the compatible-product counts and the rejection bit against flat global enumeration on 100 deterministic transcripts from the actual bank, including transcripts with no altered answer, one altered answer, and two altered answers. This certifies the state reduction and the local pair test, not a new strategy depth. Memoizing the two local transcript masks separately is compatible with the [best-balanced verified split](https://github.com/eliottcassidy2000/abstract-structures/commit/3c1e8a90beecbbafe323ad69e2620a0361457fcc), and is a natural way to revisit the capped depth-19 search. The [ordered run test](https://github.com/eliottcassidy2000/math/commit/a8354139b24c34a350961cd756e331dbec9ef4b7) is the analogous distinction between storing the geometry of a local candidate set and storing only its global size; here the retained geometry is a CRT factor rather than an order interval.
