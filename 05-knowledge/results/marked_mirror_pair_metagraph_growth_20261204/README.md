# Point one out: mirror-pair normal form and exact metagraph growth

This follows the internal-edge and reflection bridge in [22a9ba89](https://github.com/eliottcassidy2000/math/commit/22a9ba89ffdb251e80b0ff5c4d1f3bb65864cf5e). The new counting state is a tournament on the mirror pairs, with an independent graph on those same labels, and one optional centre colour per label. These are simultaneous data, not three independent isomorphism classes. The ordinary two-colour metagraph is their image after passing to all Hamiltonian spine presentations and recording complement partners.

## 1. Treat the marks as a group action

Three and five choices at the unquotiented level need not survive as three and five distinct isomorphism classes. With cyclic symmetry, picking one mark gives a single type of pointed object and kills the free cyclic action. A reflection fixing this mark leaves one pair when there are three sites and two pairs when there are five. Without the cyclic action the pointings can split.

There are exact examples of both the local and global distinctions:

* The three nonzero vectors of a binary plane form a C3 torsor under the nonzero scalars from F4. In E[2] in odd characteristic these three rays are the three abstract order-two kernels (a kernel defined over the ground field defines its corresponding 2-isogeny). Choosing one fixes a ray; this is not a claim that the elliptic curve has an automorphism rotating the three. Over F4, the five projective lines of F4² partition its 15 nonzero vectors into five packets of three; a choice of line and a nonzero point in it really is a 5×3 flag. This gives an actual 15-point model, but not a canonical labelling by the 15 Ogg primes or torsion groups.
* At a marked vertex of a pentagon, pair the remaining four in any of three ways: two boundary edges, two diagonals, or one of each. Across all five possible singletons this turns the 15 five-row Pollock pairings into three C5 orbits, with the singleton marking a phase in each. For a triangle there is just one way to pair the remainder and three choices of phase. This helps code the symmetric-pair operations; it imposes no additive height condition on a Pollock sum.
* In the rooted solids, the dodecahedral 3-fold and icosahedral 5-fold rotations are literal geometric phase changes; in the binary icosahedral group their rotational stabilizers lift to cyclic groups of order 6 and 10. The previous metagraph result shows why that rotation cannot simply be used on unpointed tournament classes. Here the phase is held in the data until the quotient, rather than asserted to survive it.

## 2. Mirror-pair normal form

**Theorem.** Self-converse tournament classes on 2m vertices are in bijection with simultaneous isomorphism classes of a pair (U,G), where U is a tournament and G is a simple undirected graph on the same m labels. On 2m+1 vertices they are in bijection with (U,G,c), where c is an arbitrary binary vertex colouring on the m labels. The automorphism group of this package is the centralizer of a converse involution in the original tournament's automorphism group.

Proof. A tournament's automorphism group has odd order: an involution swapping any two vertices would reverse their arc, and Cauchy's theorem rules out an even group. Any anti-automorphism has even order 2k and k odd (otherwise its square has even order in the automorphism group), so its kth power is an anti-involution. Any two anti-involutions a,b are conjugate by an automorphism: g=ba has odd order, a conjugates g to g^(-1), and choose j with 2j=1 modulo the order of g to get b=g^j a g^(-j). The same argument works within the stabilizer of any marked set preserved by both a and b.

An anti-involution cannot fix two vertices. Write its pairs as i+,i−, choosing i+ canonically to be the tail of their arc, and fix the central vertex z if present. For distinct i,j:
* Record i+→j+ as the arc i→j in U.
* Record i+→j− as an undirected edge ij in G; applying the anti-involution shows this is equivalent to j+→i−.
* The remaining arcs between the pairs are forced by these bits and the anti-involution. In odd order record i+→z by c(i); the arc between i− and z is then forced.

These data freely reconstruct the tournament and anti-involution. An isomorphism of underlying tournaments can be composed with an automorphism so that it conjugates the chosen anti-involutions, by the preceding conjugacy argument. It must then carry each oriented pair to an oriented pair, which is precisely simultaneous relabelling of the package. This proves both claims.

A consequence for the ordinary vertex orbits of a self-converse tournament: converse permutes them, and each orbit has odd size. A converse-invariant orbit must therefore contain a vertex fixed by the anti-involution. In odd order the orbit of z is consequently the **unique** converse-invariant orbit; all others come in pairs. In even order there are no converse-invariant vertex orbits. This is why the "one picked out" is intrinsic as an orbit, not necessarily an individually distinct vertex of the unmarked tournament.

More generally the fixed orbits of k-subsets under converse correspond to centralizer orbits of invariant k-subsets. For surjectivity, an anti-automorphism preserving a representative set powers to an anti-involution preserving it. For injectivity, if g sends invariant set A to invariant set B then gag^(-1) and a both preserve B and can be conjugated using an automorphism preserving B. In the even case invariant sets are unions of pairs. In the odd case they are unions of pairs plus z precisely when k is odd. Thus this one normal form handles every size of subset mark, not just one.

## 3. Exact counts and the first triple and quintet splits

For a permutation of the m pair labels with odd cycle lengths l_i, put
d=sum_i (l_i−1)/2 + sum_(i<j) gcd(l_i,l_j).
This counts orbits on unordered pairs: inside a cycle use cyclic separation, and between two cycles use relative phase. Any even cycle of labels precludes a fixed U, since a half-turn reverses one duad. For odd cycles there are no ordered-pair reversals and both U and G give two independent choices per duad orbit. With cycle-count c0, the Burnside contributions are 2^(2d) and 2^(2d+c0) for orders 2m and 2m+1. Divide their sums over permutations by m!. For ordinary unlabelled tournaments, the corresponding one-layer count is 2^d; combined with the diagonal case above, this gives the number of converse-merged nodes as (ordinary classes + self-converse classes)/2. The underlying self-converse enumeration problem is classical; see [Harary–Palmer](https://www.cambridge.org/core/journals/mathematika/article/abs/enumeration-of-selfconverse-digraphs/F8C5DEB410F2383274BF5080BB3A24F9). The pair normal form here is used to track the centre, tilings, and probe incidence.

| Pair labels m | Even self-converse classes (2m) | Odd self-converse classes (2m+1) |
|---:|---:|---:|
| 1 | 1 | 2 |
| 2 | 2 | 8 |
| 3 | 12 | 88 |
| 4 | 176 | 2752 |
| 5 | 8784 | 279968 |
| 6 | 1492288 | 95458560 |

The exact growth from an individual even core (U,G) is simpler than the global sum: its odd children are the 2^m centre masks modulo Aut(U,G). These sets for different even cores are disjoint and exhaust odd self-converse classes. For three labels, ten six-vertex cores are rigid as pair packages and have eight children each. Two have C3 symmetry and four children each: constant zero, constant one, a singled-out one, and a singled-out zero. Hence 88=10·8+2·4. The same census at m=4 splits the 176 cores into 168 with 16 children and eight with eight. At m=2, each of the two cores has four children; the two five-vertex nine-path nodes already have different centre deletions. The one-blue nine deletes to the four-vertex, five-path core; the three-blue nine deletes to the transitive four-vertex core. Thus we get a structural way to distinguish the two nines before counting their complement partners.

For a five-label cyclic carousel U, the automorphism group is C5: the two outneighbours and the two inneighbours of a fixed root are individually distinguished by their arcs. The auxiliary graphs invariant under rotation are exactly the four choices to include/exclude the sides and diagonals. For each such even core the odd centre necklaces have orbit counts by weight (1,1,2,2,1,1). The split at weight two or three is adjacency versus diagonal of the marked pair (or its complement). The four smallest decks in the triple and the eight in the quintet are thus exact centred expansions, not merely numeric matches. Globally m=5 Burnside has only identity, 20 three-cycles, and 24 five-cycles with nonzero contributions, explaining the new group-theoretic term at this step.

## 4. Recovering the actual blue slots, not just the blue nodes

For a self-converse tournament T with chosen anti-involution a and C its centralizer, a transversal S picks one vertex of each mirror pair. In even order, choose any Hamiltonian word in T[S] ending at x with x→a(x). Append the reflected reverse word starting at a(x). In odd order, demand x→z instead, insert z, and then append the same reflected word. This is a bijection with a-palindromic paths, with x a marked endpoint. The number of blue tilings in the full class is this count divided by |C|. Indeed a symmetric spine determines its anti-involution uniquely by its reversal, all anti-involutions are conjugate, and the automorphisms act freely on words. So the vector of endpoint counts in the transversal subtournaments is exact input for blue weight. It is finer than the number of transversals or the number of cyclic labels. It explains why distinct centre masks with identical weight can have different tiling counts.

There is a distinct recursion on individual tilings, as opposed to classes. Insert a new centre in the middle of a spine with 2m vertices. Removing it later and normalizing the exposed middle edge to point along the spine recovers the parent tiling. Record the original direction of that middle edge as a separate bit, 0 for genuine deletion/middle shortcut and 1 for a deletion that needs one reversal. The new centre has 2m−2 other free bits (after its two forced spine arcs); reflection pairs them across the centre and leaves the middle-edge bit in place. Therefore:
* Every parent tiling has 2^(2m−1) children. A symmetric parent has exactly 2^m symmetric children, half genuine deletions and half repairs; an asymmetric parent has none.
* Complement commutes with the normalized deletion and reverses the repair bit. Hence **every blue line of odd size has one genuine centre deletion and one repaired centre deletion**. For an even parent size at least four its image is a blue line at the previous size. Over each previous blue line sit 2^m blue children and 2^(2m−1)−2^m black children. Over every previous black line all 2^(2m−1) lines are black. For parent size two the sole old tiling is fixed by complement, and the size-three blue line maps to this point.

This is an actual edge growth law, not an assumption that centre deletion respects the unmarked isomorphism fibres. For instance identifying the two ends of a line with the same unmarked class would forget the genuine/repair distinction even if the two counts alone happened to agree.

## 5. A fully specified but not yet compressed black-line recursion

On the raw cube define the **mirror defect address**: for each 2-cycle of the coordinate reflection record the XOR of its two bits. Complement preserves this address. Blue is the zero address; every address supports exactly 2^(Omega−1) partner lines, where Omega is the number of reflection orbits on the coordinate set (assuming a nonempty board). When adding the middle vertex as above, append the m−1 new XOR bits. In particular black has two sources: old nonzero defects, or newborn defects on a formerly blue line. This records origin and not just the line colour.

The remaining quotient can be computed recursively without assuming a reconstruction conjecture:
1. At order n retain a representative for each class and a lookup giving an explicit relabelling into it. For the next order, a pointed tournament (T,v) is an n-class plus the out-/in-mask of the new point, modulo the automorphisms of that n-class. Use exactly one representative from each such mask orbit.
2. On each resulting state, re-mark every vertex in turn, delete the new mark, and use the n-lookup to compute the resulting pointed state. Connect those states. Components now give the unpointed classes: re-marking changes no tournament; conversely any two pointing types of the same tournament are reached by re-marking one representative. This simultaneously builds the n+1 lookup, using the explicit relabellings in each step.
3. For a line at the new order keep both marked spine words, the shared defect address, and the orientation bits at the new point. Read each end in the pointed-state lookup and push the pair to its two component labels. Treat multiplicities as distinct incidences, including loops. This generates every black and blue line with its exact multiplicity. For the next step it is essential not to replace joint endpoint data by their separate marginals.

Thus the structure is determined at every finite level by two exact constructions: simultaneous mirror pairs for the blue side and a marked-state gluing rule for all lines. The second is an algorithmic specification, not a small closed form for the black quotient, nor a proof of Chan–Pak. The search target is to find a strictly smaller closed transfer state that retains the two endpoint images and the first new defect.

## Replay of small centred data

Enumerate even spine masks fixed under chord reversal. Canonicalize each by taking the minimum mask over its Hamiltonian spine orders. For each distinct core keep one symmetric presentation; append an apex whose in-neighbours are one from each reversal pair of core vertices. For each of the 2^m choices canonicalize the child, dedup within each core, and check no collision across cores. Independently enumerate symmetric masks at the odd order and canonicalize them to check exhaustion. This was run for n=2,4,6,8, yielding 2,8,88,2752 odd children, respectively, and the distributions in §3. At n=4 the minimum child masks for the two nines are 4 and 5 (free chords lexicographic, backward=1); the corresponding minimum core masks are 2 and 0. For a separate arithmetic replay, sum the Burnside terms by odd partitions, weighting each term by 1/(product of l^(multiplicity of l) times factorial of multiplicity, over odd lengths l). This directly computes the table without listing tournaments.
