# Which prime septuples can keep the order-seven action?

Let \(H\) count ordered directed Hamiltonian paths of an ordinary tournament. The free action on the paths gives \(|\operatorname{Aut}T|\mid H(T)\). In particular the global Paley group \(C_7\rtimes C_3\) forces \(21\mid H\). Arithmetically \(21\mid7p\) means \(p=3\); \(21\) is itself a proved missing height. A Paley induced subtournament need not carry any symmetry of the whole board. If it is a *module*, uniform to each exterior vertex, all seven-vertex automorphisms do extend. In that case the exact module cover coefficients strengthen the divisibility to \(63\mid H\). Two nonuniform contacts can even remove the factor three. [One-contact and two-contact boundaries](../chanpak_terminal_seven_nonuniform_contacts_20261114/MINIMAL_PALEY_BREAK.md) · [Ordered cover coefficients and the symmetry sieve](../chanpak_terminal_seven_nonuniform_contacts_20261114/SEVEN_ORBIT.md)

The Chan–Pak conjecture asks whether every odd height except 7 and 21 occurs. In the inherited reduction the carry heights \(49,63,343\) are already realized, and ordered joins multiply heights. It remains to realize the odd primes other than 7 and their prime septuples in the allowed range. An obstruction for one global symmetry group provides a necessary exclusion criterion for the upper tournaments. The lower prime realizers for \(p\ge5\) are rigid, and at height \(7p\) for \(p\ge11\) the full automorphism group is either trivial or \(C_7\). These are inherited necessary conditions. [Chan and Pak, §6.5, Conjecture 6.2](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17) · [THM-4094, two prime lanes and finite carries](../../../01-canon/theorems/THM-4094-hamiltonian-matching-deficit-and-two-prime-lane-completeness.md) · [Prime rigidity and orbit minimum](../chanpak_63_group_actions_20261129/GROUPS.md)

## An all-orders bound on a second moving orbit

**PROVED using an exhaustive finite lemma.** The smallest prime \(p\) for which some tournament of height \(7p\) admits an order-seven automorphism is **593**. The smallest such \(p\) for which the automorphism moves **two or more** seven-orbits is **2,158,693**. In fact exactly two prime cofactors below 2,916,837 are possible with two or more moving orbits, namely 2,158,693 and 2,163,467.

On a single moving orbit one of the two seven-circulants occurs. Every other vertex is fixed and sees that orbit uniformly. The Paley choice fails by divisibility; the other choice is the carousel with steps \(1,2,3\). Its smallest prime cofactor 593 and a corresponding lower prime witness were established in the [single-orbit computation](../exponent_graph_and_cyclic_septuple_20261203/README.md). Two moving orbits alone contribute at least \(175^2\) paths by the [orbit product bound](../chanpak_63_group_actions_20261129/GROUPS.md). One elementary proof of this inequality merges any two ordered directed paths on disjoint vertex sets: compare their currently first vertices and take the one beating the other. The previous output beats the next first vertex on its own list and the pending first vertex on the other. The two input lists can be read back as subsequences. Subsequently inserting any missing vertices preserves this lower bound. This already upgrades the single-orbit minimum to the global minimum 593.

For the two-orbit assertion, a prime cofactor other than 7 forces the graph of nonuniform comparisons between moving orbits to be connected. Indeed distinct components admit independent rotations, yielding \(49\mid H\). Each fixed vertex sees each moving orbit uniformly. Take a nonuniform pair and write its two within-orbit skew masks and cross-offset mask as \((A,B,C)\). In addresses \(i,j\bmod7\), an arc from the first orbit to the second is present precisely for \(j-i\in C\).

**FINITE-EXACT.** There are \(8^2\cdot128=8192\) encodings. Reindexing the orbits by the same nonzero multiplier with independent origins, exchanging their names and taking converse leaves 70 representatives, of which 62 have a nonuniform cross-cut. These transformations suffice to cover the universe; the argument does not require them to decide all isomorphisms. The path-subset recurrence gives the following results.

| Quantity | Exact result |
|---|---:|
| Smallest \(H/7\) of a nonuniform pair | 671,191 |
| Smallest \(H/7\) after adding a fixed vertex beating one orbit and losing to the other | 2,916,837 |
| Prime values of \(H/7\) on a nonuniform pair alone | 2,158,693; 2,163,467; 3,513,421; 3,520,009; 3,550,843 |
| Labelled encodings giving such primes, with the action and labels fixed | 672 |

Coordinates of a least prime pair are \((14,42,3)\) with bit \(d\) representing difference \(d\). Here \(H=15,110,851\). The second prime can use two Paley orbits with cross-steps \(\{0,1\}\), joined nonuniformly; the global action then has order seven. These witnesses occur in the [earlier two-orbit search, §59](../chanpak_waves_20261113/README.md) and [nonuniform Paley construction](../chanpak_terminal_seven_nonuniform_contacts_20261114/SEVEN_ORBIT.md).

To prove the threshold in arbitrary order, a third moving orbit multiplies the above pair lower bound by at least 175. A single fixed vertex separating the chosen orbits already reaches the second row. In the remaining case the pair is one module \(U\): every outside vertex sees all 14 of its vertices uniformly. If the contracted slot belongs to a nontrivial strong component of the quotient, there is a directed triangle through it. Indeed if no outneighbor of the slot beats one of its inneighbors, no directed path goes from the slot to an inneighbor. The induced cyclic substitution using the two outside sites of that triangle has height \(3H(U)+B_2(U)\), with \(B_2\) the number of ordered two-path covers. Splitting each Hamiltonian path at any of its thirteen gaps proves \(B_2(U)\ge13H(U)\). This far exceeds the threshold. Otherwise the slot is a singleton strong component and other nontrivial strong components would multiply its already nonunit cofactor, giving a composite. Only singleton padding remains at a prime cofactor. This proves both claims from the finite table.

## A six-flip prime where even the cyclic action is impossible

**PROVED using an exhaustive finite lemma.** Every tournament with \(H=7\cdot2713=18,991\) is rigid. The prior six-flip repair attains precisely this height with all five marks retained. This example requires breaking even the global translation symmetry.

By the above sieve the only surviving nontrivial possibility is one carousel module in an otherwise fixed host. The contracted strong quotient \(Q\) has a marked slot, with \(b_r\) counting legal skeletons having \(r\) nonadjacent copies of the slot and one copy of every outside vertex. Other singleton components can be stripped from a prime cofactor witness. The coefficient vector of the sevenfold carousel gives
\[
 2713=25 H(Q)+234 b_2+954b_3+2160 b_4+2880 b_5+2160 b_6+720 b_7 .
\]
Here \(b_1=H(Q)\) and \(b_2\ge1\) in the strong case, by extending a twice-visited triangle skeleton by the remaining vertices. A transitive placement of the slot would instead give a multiple of 25. Solving in nonnegative integers with \(H(Q)\) odd gives only
\[
 (H(Q),b_2,b_3,b_4,b_5,b_6,b_7)
 =(43,7,0,0,0,0,0),\ (61,1,1,0,0,0,0),\ (61,2,0,0,0,0,1).
\]
Busch's bound \(H(Q)\ge5^{(|Q|-1)/3}\) forces at most eight vertices. The strong quotient census with 43 or 61 paths has two isomorphism classes on six vertices, three on seven, and four on eight. For every vertex of every one of those nine quotients, direct skeleton enumeration rejects all three vectors. [Busch's bound](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v13i1n3) · [Original 2713 construction](../prime_transport_fifth_repair_20261203/REPAIR.md)

At 163993 the symmetry outcome changes. Take a five-vertex quotient with upper-triangle bits 1101111101 (row-major, one means the lower label beats the higher). Replace site 3 by the seven-carousel on vertices 0 through 6 and attach the other quotient sites in increasing order as 7 through 10. Fix site 10. Append six fixed vertices in the word \(S,S,B,S,S,B\). An \(S\) is beaten by every preceding vertex. A \(B\) beats only site 10 and loses to all other preceding vertices. This 17-site tournament retains rotation of the carousel, and direct subset enumeration gives \(H=1,147,951=7\cdot163993\). In the [fixed-port binary tail law, THM-5085](../../../01-canon/theorems/THM-5085-fixed-port-tails-in-every-base-and-the-ternary-bank-to-ten-million.md), the four initial coordinates \((h,R,e,d)/7\) equal \((4473,4523,777,827)\) and the marked integer is 36. The [old six-flip host](../prime_transport_fifth_repair_20261203/REPAIR.md) supplies the five synchronized rows; this certificate separately establishes existence of a symmetric endpoint at the same height.

The same inverse also succeeds for the largest prior six-flip prime and the lower Fermat prime. Read bits of the tail mask from least significant to most significant, with zero giving a sink and one giving a bridge.

| Cofactor | Quotient bits | Carousel site | Fixed site after substitution | Mask | Normalized initial \((h,R,e,d)\) |
|---|---|---:|---:|---:|---|
| 65537 | 111110111011111111111 | 2 | 10 | 1 | (36813,40221,11497,13201) |
| 101921 | 1110011111111110001111111111 | 1 | 7 | 1 | (20807,81239,125,575) |
| 163993 | 1101111101 | 3 | 10 | 36 | (4473,4523,777,827) |
| 11781841 | 111010111011111110111 | 3 | 10 | 183 | (60981,67788,3776,4051) |
| 21474836633 | 110111111011111110111 | 0 | 7 | 1099757 | (11787,21309,1345,2481) |

For each fixed root, the literal seed coordinates are divided by seven because all the underlying complete path structures carry the free rotation. At a sink the state becomes \((h,2R,0,d)\); at a bridge it becomes \((h+R-e,2R-d,d,d)\). The checker independently counts the full seed and all literal prefixes through order eighteen. The largest endpoint uses the exact fixed-root recurrence thereafter. All five constructions keep a globally acting rotation on the underlying tournament. At the two six-flip target primes one may append a transitive suffix and select the five ranks of the previous terminal Pollock representation to obtain all five positive endpoint rows with that action. This choice of new fixed marks certifies the terminal sum; the path of edits from the preceding compatible board is a further constraint.

**FINITE-EXACT same-host test.** On the specific 15-vertex symmetric endpoint for 101921, flipping one or two arcs does not reach \(713435=7\cdot101921-12\). The search covers all 105 individual arcs and 5,460 unordered pairs of distinct arcs. Rotation leaves 39 one-arc and 1,104 two-arc representatives. The smallest absolute errors from 713435 are 12 at distance one and 492 at distance two. Repeating a single arc twice restores the original height 713447. This sets a lower bound of three flips on this particular host, leaving the synchronized six-flip inverse unresolved.

The intermediate upper height \(7p-12\) is 2 modulo 7 for every \(p\). Therefore no final \(+12\) repair can preserve a global order-seven action at both of its endpoints, regardless of the number of flips. A particular terminal board can acquire the action. Hamiltonian path counts, oriented arcs and frozen Pollock marks remain distinct observables throughout.

Run the following from this directory with a C++17 compiler and nauty's `gentourng` in the path.

```sh
c++ -O3 -std=c++17 paley_orbits.cpp -o /tmp/cp-paley-orbit-check
for n in 3 4 5 6 7 8; do gentourng -cq "$n"; done | /tmp/cp-paley-orbit-check
```
