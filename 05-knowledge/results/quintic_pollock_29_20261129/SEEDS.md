# Which five-vertex seeds generate the sixth vertex?

**FINITE-EXACT.** Three five-vertex isomorphism classes suffice to produce all **19** ordinary Hamiltonian path counts at six. The minimum triple is unique: the transitive tournament, the one-blue nine, and the thirteen. To generate **all 56 six-vertex classes** takes six five-vertex seeds. To generate every one-arc link between distinct classes whose heights differ by two takes **seven** seeds.

For any labeled five-vertex tournament \(B\), use the five retained square-sum bits as the outgoing contacts of a sixth vertex. Every one of the 32 possibilities has a simple-circuit witness at 29. Holding the seed fixed and changing one bit reverses exactly one physical arc. Thus the questions reduce to an exact covering problem. A seed can generate a child exactly when deleting some vertex of that child gives the seed. To generate a *particular marked flip*, one of the two deletions at the ends of the flipped arc must give the seed.

| Required coverage | Number of targets | Minimum seeds | Number of minimum seed sets |
|---|---:|---:|---:|
| Six-vertex heights | 19 | 3 | 1 |
| Six-vertex isomorphism classes | 56 | 6 | 2 |
| Unordered height pairs with an actual gain-two flip | 13 | 5 | 8 |
| Unordered pairs of classes with an actual gain-two flip | 42 | 7 | 3 |
| Every marked gain-two flip on chosen six-site representatives | 144 presentations | 7 | 3 |

The last two rows have the same three optimal seed sets. Under the zero-based row IDs of the [five-class catalog](../../../session212/cycle-levels/classes5.rows) they are \(\{0,2,3,5,6,9,10\}\), \(\{0,3,5,6,7,8,10\}\), and \(\{0,3,5,6,7,9,10\}\). The single optimal height triple is \(\{0,7,10\}\). The two full class covers are \(\{0,1,8,9,10,11\}\) and \(\{0,4,8,9,10,11\}\). Heights alone merge classes: the six-site class covers require both 15s and neither nine, whereas the optimal height triple requires precisely one of the nines.

The two nine-path seeds in IDs 7 and 5 are respectively the one-blue and three-blue classes of the [earlier marked factor theorem](../torsion_24_prime_graphs_20261129/NINES.md). They acquire the labels \(C_3\) and \(C_2^2\) there via the one-versus-three distinction. Their different behavior under the same 32 contacts gives a concrete reason to keep the distinction. The one-blue nine occurs in the unique optimum for heights. The three-blue nine occurs in **every** optimum for marked unit flips. The two groups are labels of the inherited construction; both tournaments themselves are rigid.

The invariant elliptic tournament \(R_5[R_5,\dots,R_5]\) on the 25 points supplies ten of the twelve possible seeds through induced five-subsets. It misses the three-blue nine (ID 5) and the thirteen (ID 10). Both are prime five-site tournaments. Indeed in a carousel composition any five sites occupying more than one but fewer than five blocks, and repeating a block, have a proper nontrivial module. A five-set lying in one block or occupying all five gives the carousel. The two missing classes are the usual \(W_5,U_5\) respectively (the graph \(U_5\) is obtained by reversing a distance-one arc of the carousel).

Allow an arbitrarily oriented sixth point outside these ten elliptic seeds. The resulting coverage is **55 of 56 classes**, and all 19 heights. The unique omitted class is [six-site row 44](../../../session212/cycle-levels/classes6.rows), of height 45. All six of its vertex deletions are the thirteen. A different height-45 class has six deletions equal to the eleven, and can already be produced. This locates precisely where counting by height loses the obstruction. Requiring the sixth point itself to come from the unchanged 25-point tournament restricts the deck much further, to 21 classes, as in [the complete torsion census](QUINTIC.md).

For comparison, retaining only the five rational points as the base constrains it to the regular carousel under the translation-invariant rules. Its 32 apex words give four heights \(15,33,41,43\) and seven unmarked six-site classes. The two and three consecutive selected sites give isomorphic children of height 41. At each of the other three heights the two complementary-size orbits give distinct classes. The cyclic ordering and the marked sixth point retain exactly the distinctions discarded in these counts. [Four-height formula](FIELD.md)

[seeds.py](seeds.py) uses all permutations of the exact catalogs to build dictionaries for all labeled five- and six-vertex orientations, then checks all 32 extensions per seed and all subsets of the 12 seeds. It enumerates all five-subsets of the invariant 25-point rule separately. [seed_flips.py](seed_flips.py) reverses every arc in each six-vertex representative and uses both endpoint deletions in the covering test. The minimum is over fixed five-site *isomorphism classes* with unrestricted labeled contacts.
