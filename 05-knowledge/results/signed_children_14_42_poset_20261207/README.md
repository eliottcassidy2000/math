# Exact signed children on the 42-clock, and where the poset turns into a guarded fork

Start with the [14, 42 and ±1 survey](ARCHIVE.md). The direct predecessor is the [signed escape-parent reduction](../signed_doubling_escape_primes_chanpak_20261207/README.md). Here we build an all-depth spacer family with both absolute signed children, using the *inherited* spacer response but new exact core choices. The universal signed-child lemma remains open.

## One number, two coordinate systems

For H odd put m=(H−1)/2 and r=(H+1)/2=m+1. Tripling becomes m→3m+1 or r→3r−1. Thus the same sequence is
    H: 7 → 21 → 63;
    m: 3 → 10 → 31;
    r: 4 → 11 → 32.
The sign of the constant changes with the origin; it is not itself a physical reversal. With signed doubling the two children are (2m,2m+1) and (2r−1,2r), respectively. The missing parents 7 and 21 have the unavailable centers 2H=14,42, but all four pressure points (13,15),(41,43) are physically attained, as already verified in the predecessor. The older MacNeille rewrite of the entire 14·2^j+1 ray supplies the minus child along that ray, not the plus child.

## An infinite physical fork with exact ±1

Use the [marked spacer formula](../h25_children_f1_hecke_20261130/CHILDREN.md). For a core C with a marked vertex r, let R(C,r) count spanning orders for which every consecutive arrow holds except the step entering r, if any, may point either way. Equivalently sum H(C−V(P)) over the directed paths P starting at r. Place the core, k transitive spacers, and a terminal z in dominance order. Reverse only r→z. For k≥1 this gives height H(C)+2^kR(C,r): an odd cycle containing the reversed spoke uses a path in C from r and exactly one parity of subsets of the k spacers. The other cycles are wholly in C. The odd-cycle packing formula then yields the claimed new term.

All three cores below have the same root r=0 and the same R=21:
    H=9 : [22,8,2,5,14,31]
    H=17: [6,8,42,1,15,27]
    H=19: [18,12,1,5,46,15]
As usual row i has bit j when i→j. From H=9 to H=17 reverse (2,3),(0,4),(2,5). From H=9 to H=19 reverse (0,2),(1,2),(4,5). Keep the marked terminal and all prior spacers, and insert one spacer. For every k≥1 this constructs, from a single labelled board,
    h_k=9+21·2^k
        → 17+21·2^(k+1) = 2h_k−1
        → 19+21·2^(k+1) = 2h_k+1  (the other branch, not a second step).
For instance 51 has literal children 101 and 103. The first growing parent term is 42. The three core R counts are exact, verified by enumerating the spanning orders and their exceptional incoming comparisons. All six old flips are disjoint as two bundles.

## The poset control: the join of two legal edits loses the mark's response

At the four Boolean corners of the two-edit choice, the marked profiles (H,R) are
    (9,21), (17,21), (19,21), (9,9).
The final row mask is [2,12,41,1,47,11]. Thus each bundle separately stays on the exact lower cut R=21, while their union leaves it. Fixing R is the pair of downset tests R≤21 and −R≤−21 in the signed-coordinate order. Those tests certify a state, not closure under unions of physical moves. Indeed the mixed difference in R is −12, and the transported loss grows like a power of two. This is a concrete reason to use a guarded branching poset with a response label rather than a distributive lattice of presumed independent edits.

## Second generation: three successes and an all-order obstruction in this chart

The next intercepts are 33,35,37,39. Three exact marked cores with coefficient R=42 are
    (H,r,rows)=(33,0,[34,16,3,7,13,30]),
               (35,0,[8,29,57,16,33,75,31]),
               (39,5,[246,100,80,119,34,4,48,126]).
They make the heights 33,35,39 + 21·2^(k+2), respectively, using k+1 spacers in the displayed presentation. Source changes can retain the common transitive tail and replace only the bounded core. This is existence for three grandchildren, not closure on the entire next layer.

**No marked tournament with H=37 has R of odd part 21.** Since 37 is prime, the core has one nonsingleton strong component S of count 37 and all other components are singletons, by ordered-join multiplicativity and the Hamiltonian-cycle bound for nontrivial strong components. S has at most seven vertices by the [strong floor at order eight](../../../01-canon/theorems/THM-1370-h-spectrum-omits-7-21-all-n.md) (see also [Busch](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v13i1n3)). Strong orders up to five have no 37. The spacers can change R only as follows, by the path-sum formula for R:
- mark in S: trailing singletons supply arbitrary include/omit choices, so the odd part is that of R(S,r);
- mark after S: no path starting there can enter S, so the odd part is 37;
- mark before S: the directed path may use any later singleton and may use an empty or any nonempty directed path in S. Hence the odd part is that of U(S)=Σ H(S−V(P)), summing over all directed paths in S including empty. Equivalently U(S)=(|S|+1)H(S)+the number of spanning orders of S with exactly one invalid consecutive comparison, by inserting a separator between the two valid chunks.

The [complete labelled order-six/seven audit](audit37.cpp) scans the possible strong S, counts H by endpoint subset DP, and reads R and U by literal permutations. Neither core marks nor prefix marks yield odd part 21. The prefix odd parts are {11,47} at order six and {185} at order seven. Thus padding cannot repair the missing intercept-37 profile on a coefficient 21·2^j. This does not exclude any scalar height 37+21·2^(k+2): it excludes only this intercept/clock representation. To continue the exact signed recursion, try a different intercept or a return with more continuation data.

The universal proof target stays as in the predecessor: a physical signed child for an arbitrary admissible parent, not one infinite ray and not the mere existence of a marked lift on an abstract lower cut.
