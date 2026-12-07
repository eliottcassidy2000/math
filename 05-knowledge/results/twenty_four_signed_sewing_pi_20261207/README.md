# Why 24 appears at order ten: a signed difference-cover calculation

This extends the [metagraph atlas](../metagraph_score_rotor_mirror_20261207/README.md) and the [folded controller rule](../metagraph_score_rotor_mirror_20261207/FOLDED.md).

## The 24 are six four-element fibers, not 24 symmetries of a tournament

Read a blue self-loop from its open port to its closed port. An isomorphism between the two orientations can be chosen to commute with the marked anti-involution α: all reversing involutions are conjugate by odd-order automorphisms. At n=2k the centralizer is the signed permutation group C₂ wr S_k, of order 2^k k!. Write a candidate relabeling as σ. On ordered arc signs it must satisfy

    a(σi,σj) = (−1)^f(σi,σj) a(i,j),

where f is 0 on spine pairs and 1 elsewhere. If using unordered positions sorted by index, add one sign whenever the permutation reverses the ordered endpoints. The spine, the α-reflection constraints, and the pin a(0,n−1)=+1 are all affine binary equations. Propagating parity around their orbits is a complete feasibility test for σ; unlike checking the scalar scores, it recovers the tiling. The replay solves these equations by parity union-find and independently groups successful open ports by α-symmetric Hamilton paths to eliminate repetitions.

| Tournament order | Signed relabelings checked | Open sewings | Folded permutations | Sign lifts per fold | Cycle type |
|---:|---:|---:|---:|---:|---|
| 4 | 8 | 1 | 1 | 1 | 4 |
| 6 | 48 | 2 | 1 | 2 | 3,3 |
| 8 | 384 | 4 | 2 | 2 | 8 |
| 10 | 3840 | 24 | 6 | 4 | 5,5 |
| 12 | 46080 | 88 | 22 | 4 | 12 |
| 14 | 645120 | 288 | 36 | 8 | 7,7 |

In all six rows the successful equations have no free tiling bit after fixing open. In all six rows each successful open port is a separate isomorphism class, hence a single loop. At ten, the six controller permutations (one-line, zero based) are

    13042  24103  30421  40312  42013  42301.

Each is a five-cycle with four signed lifts, an affine 2-plane. All 24 signed relabelings have cycle type (5)(5). The intersection of the six translation spaces in the five original sign positions is {0}, so no common nontrivial sign XOR translates all six fibers. This is a measured break from the early doubling rule, not a claim that every even order follows the table's observed pattern.

## Why Hamiltonian spines become group-theoretic difference covers

For σ consisting of two k-cycles with k odd, every unordered pair orbit has k elements, and σ^k returns both endpoints, not just the unordered pair. Its reversal product must be +1, so every orbit has an odd number of spine edges. There are 2k−1 orbits and exactly 2k−1 spine edges. Therefore every orbit contains **exactly one spine edge**, and this condition is sufficient: propagate its value around the orbit. The unique resulting tournament is α-symmetric (applying the reflected converse gives another solution), and the long chord decides the open/closed direction.

If the two σ cycles are indexed by Z/k, the same condition reads: the paths use each undirected cyclic distance 1,…,(k−1)/2 once in **each** cycle, and each of the k cross-cycle differences once. This is a precise bridge to difference-family or terrace constructions, rather than just the number 24 on both sides.

There is a contrasting exact rule when n=2k, k is even, and σ is a single n-cycle commuting with α. Then α=σ^k. On directed distance-d comparisons with 1≤d<k, each window of k updates must reverse the sign. Since k is even, each such window contains an odd number of spine edges, and in particular each of these orbits needs at least two spine edges. The diameter orbit returns with endpoints exchanged and needs an odd number, at least one. The n−1-edge budget is tight again: **two per non-diameter distance and one diameter**. The two edges at a given non-diameter distance are α-partners since the spine is reflected. Conversely those quotas give the required sign transport, including the reflection, and pin every orbit uniquely. So a permutation family of this cycle type can be counted without enumerating any tournaments.

## Three meanings of the same number

- **Group combinatorics.** S₄ has 24 elements and naturally fibers over the six unordered duads of four labels, each fiber a torsor for C₂×C₂ (order the duad and its complement separately). The tournament has the same 6×4 *shape*, whereas its actual relabelings are of order five. The six translations have no common nonzero raw sign XOR. There is no induced S₄ action here, and no order-24 automorphism group of a tournament.
- **The other 24 with a genuine different action.** SL₂(F₃) has order 24: eight nonzero first columns, three choices of second column for determinant one. It is the binary tetrahedral group; quotienting by its central sign gives a 12-element projective action. PGL₂(F₃), in contrast, is S₄ acting on the four points of the projective line, the arithmetic 3+1. The Hurwitz units give the 24-cell realization of the binary tetrahedral group; compare [Voight's Hurwitz order](https://link.springer.com/chapter/10.1007/978-3-030-56694-4_11). Its 8×3 says an action on nonzero vectors with three compatible completions, not a quotient of these blue-loop fibers. The (1,2,4) early metagraph rail is therefore a poor argument for invoking a universal binary symmetry: the shared translation space has already collapsed by order ten.
- **Ramanujan's pi correction.** Put q=exp(−π√190) and A=(√2 φ³(3+√10))¹². The even Weber product gives A=q⁻¹−24+276q−2048q²+O(q³). Here −24 is the linear coefficient of (1−q)²⁴, and 276=binom(24,2); products beyond the first odd factor first enter at the following degree. Thus log(A+24)/√190 exceeds π by 276 q²/√190+O(q³), about 4.88·10⁻³⁷. See [Ramanujan's original paper](https://ramanujan.sirinudi.org/Volumes/published/ram06.html), [Berndt's discussion of the Weber normalization](https://doi.org/10.1098/rsta.2018.0437), and [the eta-discriminant product](https://leanprover-community.github.io/mathlib4_docs/Mathlib/NumberTheory/ModularForms/Discriminant.html). The four biquadratic Pell conjugates also have trace (U−U⁻¹)(V−V⁻¹)=4·6 for U=2+√5,V=3+√10: another exact computation, not an explanation of the metagraph.
 
A useful test of the analogy: the equal-weight modular product first forgets all tags, which is why its second coefficient is just binom(24,2). The tournament's first-order data do not even cancel uniformly after keeping the original sign positions. Its sign Walsh vector has value 24 on the trivial character, 12 on the first individual sign, −4 on the second, and 0 on the other three individual signs. The middle-sign marginal really is balanced, but joint signs retain more information. The structural lesson is to record the orbit, the fiber, and the statistic before equating equal totals.

Order twelve makes 88 again (22×4), matching the *number* of order-seven self-converse classes; order fourteen gives 288 (36×8). The count mechanisms differ. The next target is a direct enumeration of the difference-cover permutations, possibly with a recurrence for their signed fibers. The parity equations above give a smaller exact problem on group elements, not an all-order assertion that these are the only cycle types.

Run `node sew.cjs` for the parity census and independent class checks.

## A two-resolution 24-cell chart

The six marked controller permutations admit a three-by-eight grouping too. In the inverse folded permutation look at which links of the four-link half-spine are carried to adjacent pairs. In the displayed order the masks are 0000, 1000, 0100, 0100, 1000, 1010. Group the even masks together and the two kinds of odd mask separately. Each group now contains two affine squares, eight loops.

The D₄ root model of the 24-cell consists of ±e_i±e_j over six coordinate duads. Each duad is a square; pairing complementary duads gives three eight-root cross polytopes. Mapping the three marked packets to the three ways to split four labels into two duads, then matching the two squares within each packet, gives an exact incidence dictionary of these two partitions. It does not identify the Hamming geometry of the five sign positions with the Euclidean geometry of the 24-cell, or make the metagraph into a symmetry group.

The 5- and 7-cycle labels flanking order 12 also give the odd square gap 7²−5²=24. In general the gap around 2q is 8q, and |SL₂(F_q)|=q(q²−1); equality singles out q=3. Equating the consecutive-leg Pythagorean family's even leg 2q(q+1) to that same group order also singles out q=3 and gives (7,24,25). The uniqueness is exact, though it does not count tournament loops.
