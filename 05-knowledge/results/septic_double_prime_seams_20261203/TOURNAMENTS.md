# Which prime septuples admit a genuine sevenfold tournament symmetry?

**PROVED with the finite certificates below.** The two smallest primes \(p\) for which an ordinary tournament has both an automorphism of order seven and exactly \(7p\) directed Hamiltonian paths are **593 and 827**. Both upper boards have ten vertices. On the same labelled vertices one reaches \(p\) paths in respectively **four and six arc reversals**, and those distances are minimal on the ten-site boards. The results below also realize \(2p\) as an ordinary one-arc *gain* for every realizable prime \(p\).

The inherited seven-circulant minima are 175 and 189. The sharp strong gap after those two numbers is 2163; the earlier bounded census already found 4151 as the minimum at order ten. The proof here selects a *prime quotient*, obtains the next all-orders exclusion and gives the two physical switches and a fourteen-site symmetric Fermat construction. The two old nine-site counts 2163 and 2205 have composite quotients. [THM-5094, cyclic-orbit profile cost](../../../01-canon/theorems/THM-5094-cyclic-orbit-profile-cost-and-sharp-sevenfold-path-floor.md) · [THM-5099, sharp seven-symmetry gap](../../../01-canon/theorems/THM-5099-value-refined-scc-recurrence-and-sharp-seven-symmetry-gap.md) · [Historical bounded census at order ten](../session239_sequence_engines_20261110/proof_bridges/PROOF.md)

## Substitution separates the starting height from the gain

At a vertex \(v\) of a tournament \(T\), insert a nonempty tournament \(M\). All its vertices retain the old external incidences of \(v\). Let \(A_k(M)\) count ordered lists of \(k\) nonempty directed paths partitioning \(M\). Let \(B_k(T,v)\) count directed sequences visiting every external vertex once and the symbol \(v\) exactly \(k\) times, with no consecutive copies of that symbol. Cutting each Hamiltonian path at its maximal runs inside \(M\) gives the exact formula
\[
 H(T[v\leftarrow M])=\sum_{k\ge1} B_k(T,v) A_k(M),\qquad B_1(T,v)=H(T).
\]
For a fixed ordering of the external vertices, every backward internal adjacency requires a copy of \(v\) between its ends; except for such gaps, every compatible mediation or end insertion is optional. This gives a finite binomial-coefficient calculation of the \(B_k\). The same formula applies with the first or last visited block prescribed by restricting the context words.

On \(\mathbf F_7\) let \(C\) point along differences \(1,2,3\) and let \(P\) point along \(1,2,4\). The latter is Paley. The seven arcs of difference 3 are exactly the reversals taking \(C\) to \(P\). The two profiles, in order of the number of blocks, are
\[
\begin{split}
 A(C)&=(175,1638,6678,15120,20160,15120,5040),\\
 A(P)&=(189,1638,6678,15120,20160,15120,5040).
\end{split}
\]
To verify, group the \(7!\) linear orders by their number \(d\) of backward consecutive arcs. Each order contributes \(\binom{6-d}{k-1-d}\) to \(A_k\), with out-of-range binomials zero. Thus in **every** rooted exterior,
\[
 H(T[v\leftarrow P])-H(T[v\leftarrow C])=14H(T).
\]
For a specified address inside the module the difference in paths starting there is **twice the number of Hamiltonian paths of \(T\) starting at \(v\)**. Restrict the context to words beginning at the slot. The seven translations equidistribute the contributions among its possible first addresses at either endpoint, and only the single-run coefficient changes. The terminal assertion is identical. For a witness with \(H=p\), append an upstream singleton and use that singleton as the slot. The ordinary counts then run from \(175p\) to \(189p\), the starts at a specified address from \(25p\) to \(27p\).

The same seven-arc cube contains a sharper ordinary operation. Encode a state by a seven-bit mask that reverses the arc \(j\to j+3\) for each set bit \(j\). **Masks 25 and 9 differ by one actual arc** and have respective first counts 155 and 157, with the same remaining coordinates \((1506,6306,14640,19920,15120,5040)\). Their substitution into *any* slot gives ordinary gain exactly \(2H(T)\), regardless of the external incidences. Across the 448 undirected cube edges exactly 28 have equal higher coordinates and first counts differing by two. For \(r\) distinct chosen slots, the full alternating difference across independently using 25 or 9 equals \(2^rH(T)\): terms cancel unless each slot appears once in the projected path. This iterates doubling as a finite difference of actual path counts. The individual starting heights still involve all the \(B_k\).

## The first two primes, over all orders

The profile gcds are 7 for \(C\) and 63 for \(P\), also recorded as context contents in prior work. The two profiles give the stronger linked relation
\[
 H(T[v\leftarrow C])/7=25h+18R,\qquad
 H(T[v\leftarrow P])/7=27h+18R,
\]
where \(h=H(T)\) and \(R=13 B_2+53 B_3+120B_4+160B_5+120B_6+40B_7\). In particular a Paley module cannot occur in any \(7p\) tournament for prime \(p\), since 63 would divide its count. Taking the one-site or directed-triangle context already realizes gcds 7 and 63 for the two full context families. [Earlier content data](../eight_nine_twentyseven_20261112/content/NORMALIZATION_PROBE.md)

An order-seven automorphism with at least two moving vertex orbits forces \(H\ge175^2>7\cdot827\) by THM-5094. With one moving orbit it has a seven-vertex module: every fixed vertex sees the entire orbit in one direction. Its internal circulation is one of the eight choices of one signed step from each opposite pair. Multipliers give two orbits of sizes six and two, represented by \(C,P\), with distinct Hamiltonian counts. Thus only \(C\) can contribute. The strongly connected component containing it has count divisible by seven because translations act freely on its ordered paths. Its count is at least 175; since component counts multiply to \(7p\), its count must be \(7p\) and the exterior components must all have count one. These exterior components are singletons. It suffices to contract the module inside the strong component and study its strong rooted quotient.

The lists below use *all* labelled tournaments at fixed root vertex 0 of the indicated quotient order, retaining the strong ones. The entry is \(H(T[0\leftarrow C])/7\).

| Quotient order | Number of strong labelled quotients | Normalized values needed for the threshold |
|---:|---:|---|
| 1 | 1 | 25 |
| 2 | 0 | |
| 3 | 2 | 309 in both cases |
| 4 | 24 | 593 in 12 cases; 827 in 12 cases |
| 5 | 544 | Minimum 927 |

Every strong tournament on at least five vertices contains a directed five-cycle through the specified vertex. Here is the short argument. A vertex lies in a triangle: otherwise its inneighbors dominate its outneighbors, preventing a return path. Extend any directed cycle through it by one vertex if an external vertex has both kinds of contact with the cycle, by insertion at a transition. Otherwise each external vertex wholly dominates or is dominated by the cycle. Strongness supplies an edge from a dominated vertex to a dominating one (and vertices of each kind). Replace one cycle vertex other than the specified root by that ordered pair. This grows the cycle by one, so iteration reaches five. Retaining that five-site quotient retains an induced inflated subgraph, and adding vertices cannot decrease the path count: insert a new vertex at the start, end, or a compatible transition in every old Hamiltonian path; deletion recovers its input. Consequently 927 is a valid lower bound for every quotient of order at least five. The preceding four rows and elementary primality of 593 and 827 prove the all-orders assertion. In particular a witness for \(7\cdot233\) or \(7\cdot257\) must break order-seven symmetry.

At total orders 7, 8 and 9 the numbers of ordinary isomorphism classes with a single seven-cycle automorphism fixing the remaining vertices are **2, 4, 8**, respectively. There are two choices for the module up to isomorphism, and the zero, one or two outside vertices form respectively 1, 2 or 4 binary-colored tournament classes. The module is unique: overlapping distinct strong modules cannot partially intersect, and two seven-subsets cannot be disjoint at these orders. For partial overlap the module property forces one entire difference to dominate, or be dominated by, the intersection inside its strong module. At order nine the four context types are the three placements of a marked slot in a transitive triple and a marked slot in a directed triangle. Thus the 8 ordinary classes split by path counts as \(175,189,2163,2205\) with multiplicities \(3,3,1,1\). These counts use a different predicate from the five-support counts \(4,12,48\) in the same orders. [Earlier five-support census](../golden_prime_seams_20261203/FIVE.md)

## Physical ten-site switches and the seven equal path families

For a four-site rooted quotient initialize smaller labels pointing to larger ones, then reverse arcs in its bitmask in lexicographic pair order starting at bit zero. Inflate slot zero with \(C\), labelled 0 through 6. Original quotient labels 1, 2, 3 become 7, 8, 9. The following reversals act on those resulting ten-site tournaments.

| Prime \(p\) | Quotient mask | Start \(7p\) | Pairs to reverse to obtain \(p\) | Smallest number on this host |
|---:|---:|---:|---|---:|
| 593 | 17 | 4,151 | (0,1), (2,3), (6,9), (7,9) | 4 |
| 827 | 4 | 5,789 | (0,1), (0,2), (0,3), (1,6), (1,9), (2,6) | 6 |

Subset path DP checks both endpoints. Exhausting the 15,225 masks of weights one through three for the first board and 1,385,979 of weights one through five for the second gives the lower bounds. The verifier reduces only by cyclic translation of the seven labels, an actual symmetry of the given starting board. The minimum distances concern these fixed ten-site hosts. Larger boards can add marked incidences. The involution of the strong four-site quotient giving its converse exchanges the two root classes for each of the two values: its ordinary automorphism group is trivial by the two outdegree classes of size two and their internal arcs. Its unique anti-isomorphism cannot fix two vertices, and an involution on four sites cannot fix exactly one. Thus the two displayed ten-site upper boards exhaust the respective symmetric instances up to isomorphism and converse.

Within either upper tournament, record the *first visited address of its seven-module* on each Hamiltonian path. Each path has such an address. Translations act freely and transitively on the address set. Hence the seven fibers of this statistic all have cardinality \(p\). Selecting one address, an unordered pair, or all seven therefore selects exactly \(p,2p,7p\) Hamiltonian paths on the **same** graph. The whole ordinary path count of a tournament is odd; \(2p\) here is the cardinality of a specified path family, or the ordinary one-arc gain above.

## A minimum-order seven-symmetric Fermat construction

**FINITE-EXACT existence and minimality.** A tournament with an order-seven symmetry realizes \(458759=7\cdot65537\) on exactly **fourteen vertices**. Use the eight-vertex quotient whose outgoing neighbor masks in the original order are
\[
                 (190,220,248,240,96,194,129,16).
\]
Replace vertex 2 (zero-based) by the seven-carousel, labelled 0 through 6. The other quotient vertices in their old increasing order receive labels 7 through 13. Its complete context vector is \(B=(185,138,30,0,0,0,0)\), so the construction has
\[
 H/7=25\cdot185+234\cdot138+954\cdot30=65537.
\]
Every first-address fiber therefore has exactly 65,537 paths, and an unordered pair selects 131,074. The Paley replacement gives an ordinary gain of \(14\cdot185=2590\). This ties the absolute Fermat target to a physical order-seven action. For order below fourteen there is room for only one moving orbit. Its module must be the carousel, and the quotient has at most seven vertices. The checker tests every rooted quotient in the complete catalogues of sizes 1 through 7 (1, 1, 2, 4, 12, 56 and 456 ordinary classes, with all root choices). None satisfies the displayed target equation. The fourteen-vertex certificate attains the resulting lower bound. This is minimality under the order-seven symmetry requirement. [Catalogue and input provenance](../../../session212/cycle-levels/CYCLE_LEVELS.md)

**Five actual arcs reach the ordinary prime on the same labelled host.** Starting from this upper board, reverse
\[
                     (0,3),\ (0,9),\ (4,10),\ (6,8),\ (7,12).
\]
The resulting ordinary Hamiltonian count is exactly 65,537, independently checked by integer subset DP. This exhibits both ordinary endpoints as well as the canonical equal path families inside the symmetric upper endpoint. The exterior incidences matter. If only the internal seven-site tournament is changed, its first three ordered-cover counts are respectively at least \(1,126,1806\): every ordered partition into nonempty blocks contributes a Hamiltonian path within each part. The transitive tournament attains all three lower bounds simultaneously. Thus the minimum at this fixed exterior is
\[
         185+138\cdot126+30\cdot1806=71753>65537.
\]
Keeping the seven internal vertices as a carousel while changing only the exterior quotient also leaves seven dividing the total. The five flips cross both boundaries.

**All four ordinary Fermat targets on this board.** From the same fixed \(458759\) source, the exact arc-reversal distances are:

| Target | Distance | One shortest set |
|---:|---:|---|
| 65,537 | 5 | (0,3), (0,9), (4,10), (6,8), (7,12) |
| 65,539 | 4 | (0,11), (0,12), (7,12), (2,3) |
| 458,761 | 4 | (0,8), (5,12), (8,12), (2,3) |

There are exactly 14 four-arc masks for 65,539 and seven for 458,761. Each of the latter is a cyclic translate of the displayed one. Any mask in the first family shares at most one arc with any in the second. In particular the two displayed shortest masks share the physical arc (2,3). If both families of flips are applied by symmetric difference, none of the resulting fourth corners has height 65,537: the smallest absolute discrepancy is 15,964. Thus fitting these four counts on one labelled ground set does not complete them as a commuting square along these shortest directions.

The radius certificate tests every possible last flip after every prefix of up to three flips. Translating the prefix by the cyclic symmetry reduces the four prefix counts to 1, 31, 765 and 18,495. For a final possible directed edge \(i\to j\), compute \(G_{ij}\) by summing over all splits of the vertex set: multiply the paths on the left ending at \(i\) by the paths on the complementary right starting at \(j\). These are precisely the permutations whose consecutive \(i,j\) link would make a Hamiltonian path, with all other links present. Reversing \(i\to j\) therefore gives the exact count \(H-G_{ij}+G_{ji}\). Disjoint nonempty splits ensure there is no double counting or dependence on the status of that final link.

**Boundary for Pollock synchronization.** On fourteen sites even the largest possible sum of five marked tetrahedral rows is only \(5(14^3-14)/6=2275\). More strongly, the seven shortest moves at the septuple all raise the cyclic-triangle count by twelve, and no amount of upstream or downstream transitive padding makes the *same four reversals* give the required five-positive-row step \(229379\to229380\), even with new marks. To see completeness, the two heights have respectively 441 and 619 sorted five-positive-row decompositions. Match them under at most four positive and at most four negative units of index change. Sorted matching minimizes either sum by uncrossing. Enumerating the assignments on the surviving pairs leaves 119 records. Given a suffix of size \(s\), each core index is \(s+1+d^+\) with its actual degree increment. The remaining allowable marked indices are distinct stationary exterior ranks below or above the core interval. Testing these multisets for all 119 records finds none. Once \(s\) exceeds the largest lower rank no core mark can participate. The cyclic symmetry transfers the test to the other six moves. The larger [synchronized five-row witnesses](../five_site_fermat_lifts_20261203/LIFTS.md) still achieve both absolute score starts.

A recalibration retaining the new symmetric upper start and its four-arc ordinary response is possible with three additional reversals. Put a transitive suffix of length 102 under the new core; mark the five suffix ranks \(22,27,36,62,102\). Reverse the adjacent suffix pairs at ranks \(22/23,27/28,35/36\) together with the four core arcs for the 458,761 target. The suffix stays transitive, and its marked score increases by \(253+378-630=1\). This yields both prescribed septuple endpoints in **seven** actual flips, with the five marks outside the core.

## Which of these observations descend through the septic action?

For the given septic splitting group \(G=\operatorname{AGL}(1,7)\), the Paley orientation has stabilizer of order 21 (translation and square multiplier). Its converse pair is preserved by all of \(G\). The carousel orientation has stabilizer equal to the translations, and only multipliers \(\pm1\) preserve it up to converse. Thus the necessary and sufficient degrees of the connected covers choosing an orientation in the two orbits are respectively 2 and 6. Identifying converses gives degrees 1 and 3. This separates the arithmetic Paley chart from the carousel required by a prime sevenfold path count. On matching independently indexed roots for the two septics, multiplication by 2 preserves the Paley orientation and rotates three distinct carousel orientations. [Septic arithmetic and root pairing](../golden_septic_paley_pollock_20261203/README.md)

Since \(G\) is sharply two-transitive, choosing one address has index 7 and choosing an unordered pair has index 21. **Simultaneously choosing any oriented tournament on the seven addresses and an unordered pair has index 42.** In fact the only affine element preserving both is the identity: it cannot transpose the endpoints of the pair without reversing their arc, and fixing two points individually determines an affine map. This argument works over every prime field for its full one-dimensional affine group. At a good prime the simultaneous datum can therefore descend over the residue field exactly when the septic splits completely there. A singleton alone can descend for any nontranslation slope. An unordered pair alone can descend for the identity or a reflection, as follows from the cycle lengths. The one- and two-address path filters require these markings; choosing all seven requires none. The multiplier at \(p=593\) is 2 and at \(p=827\) it is −1, so their carousel orientations respectively return after three and two Frobenius iterations. The complete-splitting assertion concerns the resulting marked finite-set action and does not equate a Frobenius class with the integer Hamiltonian count.

**Reproduce from this directory.** Run `python3 -B tournaments_check.py` for the complete cube profiles, quotient thresholds, ordinary endpoint counts, and stabilizers. Run `c++ -O3 -std=c++17 tournaments_distance.cpp -o /tmp/septic_distance_replay` followed by `/tmp/septic_distance_replay` for the 10-site distance lower bounds. For the 14-site radius-four census run `c++ -O3 -std=c++17 tournaments_fermat_radius.cpp -o /tmp/septic_fermat_final` and `/tmp/septic_fermat_final`. The finite inputs are deterministic and self-contained.
