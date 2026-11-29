# Moore cycles versus Chan–Pak gaps: the 63 core and its one-sided exit

November 29, 2026. [Chan–Pak, Conjecture 6.2](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf) asks whether every positive odd integer except 7 and 21 occurs as a tournament Hamiltonian-path count \(H\). The [degree-57 diameter-two Moore graph](https://www.mdpi.com/2227-7390/14/23/4318) remains unresolved. No implication between the two unsolved statements is claimed. This note identifies an exact transfer and tests the natural candidate 63 for the next obstruction.

## 1. A physical cycle transfers to tournament order, not to a count

For degree 2, the Moore graph of radius \(r\) is \(C_{2r+1}\) (diameter two selects \(C_5\)). Orient one ring cyclically, and complete its missing pairs to a tournament on the same vertices. This produces exactly the strong-tournament spectrum at this order: every completion is strong and every strong tournament has a Hamiltonian cycle, so can be relabelled as a completion of the marked ring. In a larger tournament, insertion of one extra vertex into a directed path preserves the order of the old vertices and hence injects spanning paths from any induced subtournament. Thus a ring of length \(n\) forces at least the minimum strong count at order \(n\), even after adding vertices.

The [Moon–Busch exact strong minimum](https://www.combinatorics.org/ojs/index.php/eljc/article/download/v13i1n3/pdf) yields:

| Directed ring length | Minimum Hamiltonian paths after tournament completion |
|---:|---:|
| 5 | 9 |
| 7 | 25 |
| 21 | \(3\cdot5^6=46875\) |
| 63 | \(3\cdot5^{20}=286102294921875\) |

A bare directed odd cycle instead gives \(1+t\) in the sparse odd-cycle packing polynomial, regardless of its length. The [Grinberg–Stanley path-count specialization](https://arxiv.org/abs/2307.05569) at 2 applies to the **completed tournament**, not the sparse cycle. An exact transfer must therefore retain at least vertex support or length. Compare the earlier [marked pentagon packing transfer](../moore_chanpak_pentagon_packing_20261128/README.md).

On the graph side there is a real link between the numerals: [Petersen has no 7-cycle, while Hoffman–Singleton has heptagons, each forcing two 21-cycles](../moore_57_heptagon_21_residual_cuts_20261127/README.md); [a hypothetical degree-57 graph would contain 63-cycles](../moore57_fibonacci_triangular_branch_cycles_20261128/README.md). But none of those numbers is the path count obtained by completing the corresponding ring. In particular a 63-cycle cannot directly produce a tournament count of 63.

## 2. The next number on the 7, 21, 63 ladder is not missing

There are exactly **two** strong isomorphism classes of tournaments with \(H=63\); both have eight vertices and are converses. Together with arbitrary singleton strong components in the total order of components, these give all tournaments of count 63. More strongly:

> Every tournament with count 63 has exactly one single-arc flip to 61 and none to 65.

**Reduction to finite strong cores.** Strong components are totally ordered; every Hamiltonian path traverses them in that order, so their counts multiply. At orders 3 through 6 all strong spectra are obtained by completing a fixed directed Hamiltonian cycle; the finite census gives:
  
- 3: \(3\).
- 4: \(5\).
- 5: \(9,11,13,15\).
- 6: \(15,17,19,23,25,27,29,31,33,37,41,43,45\).

At order at least 7 the strong minimum is at least 25. Thus 7 is impossible even with several components (it is prime); 21 is also impossible, since its only nontrivial factorization uses 7. For 63, every nontrivial factorization has a factor 7 or 21, so precisely one nonsingleton component can occur. Its order cannot exceed 8 because the minimum at 9 is 75 and the minimum increases. The \(2^{14}\) completions of a fixed directed ring of order 7 contain no 63, by subset path counting. So order 8 is necessary.

**Complete order-8 census.** Exhaust the \(2^{20}\) free orientations of the remaining chords of a fixed 8-ring. There are 16 labelled completions with count 63, split 8 and 8 between the two isomorphism classes. Canonical forms sort by outdegree and exhaust permutations inside equal-degree classes. One can represent the two classes by out-neighbor bit rows (vertices 0 through 7):
  
    102 252 248 241 225 192 128 1
     50 252 249 241 224 192 129 1

Each has exactly one Hamiltonian cycle. Reversing an arc of the first representative gives 61 only on the pair \(\{0,4\}\), gives 63 on three twin-pair internal arcs (up to isomorphism these flips do nothing), and never gives 65. The converse has the same exit counts. In each flip test the subset recurrence starts at each singleton path and extends by every outgoing edge to a new vertex.

**Why padding cannot produce a missing exit.** For an internal flip on the 8-core, the outside singleton order and all its relations to the core are preserved, so the new total is exactly the edited core count. For any other flip the core remains an induced strong tournament with count 63. If it gains a vertex in its strong component, the component has count at least 75. Otherwise that component is unchanged and the total count is a multiple of 63. Thus no outside flip can reach either 61 or 65. The same argument shows the successful flip to 61 is unique at any size.

This gives an actual obstruction on the Chan–Pak **metagraph** rather than in its value spectrum. The 7 and 21 holes are vertex-value exclusions; 63 exists, but is a one-sided obstruction for an induction that insists a count-63 witness have both exits to its odd neighbors. It does not exclude 65 or imply that the full spectrum has another gap.

## 3. A positive Moore-to-tournament transfer via overlapping cycles

In a degree-\(d\) diameter-two Moore graph, root at \(r\) and pair up \(2\lfloor d/2\rfloor\) of its branches. Each branch pair has \(d-1\) leaf-matching edges. Choosing any one gives a pentagon through the root, the two hubs and the two chosen leaves. Disjoint pairs of branches give pentagons sharing **exactly** the root, not any edges. They can all be oriented cyclically at once. This construction only needs the indicated pairwise matchings, so also gives certificates on a partial branch chart. For odd \(d\), there are \(d!(d-1)^k/(2^k k!)\) such undirected bouquets rooted at \(r\), where \(k=(d-1)/2\).

Each completed pentagon has at least 9 Hamiltonian paths. When two subtournaments meet exactly at \(r\), independently chosen Hamiltonian paths can be merged preserving both orders: split each path immediately before and after \(r\), then interleave the two prefixes and the two suffixes separately. To interleave two directed paths, choose whichever current head beats the other head and iterate. The chosen vertex points both to the next head of its own path and to the other head. The end of the merged prefix points to \(r\), and \(r\) points to the start of the merged suffix. Restricting the merged path to either vertex set recovers the choice, so the count is at least the product. Inducting over the rooted bouquet and then inserting outside vertices gives the lower bound \(9^{\lfloor d/2\rfloor}\) for **every tournament completion of this marked orientation**.

So Petersen supplies a one-pentagon rooted gadget, Hoffman–Singleton supplies three, and degree 57 would supply 28, forcing at least \(9^{28}\) paths from a 113-vertex marked seed. This goes beyond vertex-disjoint packings: routing through a shared root still multiplies the available path orders. It is an exact asymmetry between the problems: Moore saturation gives *more* guaranteed paths on these orientations, not excluded scalar counts. The useful common abstraction retains the support and the choice of edit, rather than leaving only the numerical labels.

**Replays:** node replay.js checks all orders 3 through 7, the converse witnesses, the Hamiltonian cycles, and the 28 possible flips of each eight-vertex class. Compile census8.cpp with g++ -O3 -std=c++20 and run it to check completeness of the two-class classification.
