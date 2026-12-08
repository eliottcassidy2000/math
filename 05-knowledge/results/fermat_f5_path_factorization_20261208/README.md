# What Euler's factorization changes in the first composite Fermat tournament

This follows the [Fermat factor carry and constructible-depth calculation](https://github.com/eliottcassidy2000/math/commit/a9dcf43520edd8a04130d2b14be1f36c626fac84) and the [backwards seam](../decimal_collatz_absolute_1025_carry_20261208/README.md). Figuring out whether all sufficiently late Fermat numbers are composite is not needed for this result. See [the Euler argument](https://www.andrew.cmu.edu/user/avigad/Papers/method.pdf) for 641=1+5·128=5⁴+2⁴, and the [Fermat factor records](https://www.fermatsearch.org/factors/faclist.php).

## Two actual path structures at F₅

The first five Fermat counts 3,5,17,257,65537 are prime. The **sixth** is F₅=2³²+1=641·6700417, with both factors prime (included trial-division check).

* **Strong seam on 34 vertices.** Put u→TT₃₂→v and v→u. One Hamiltonian path avoids v→u. Each of the other 2³² paths puts an arbitrary subset of the spine in the increasing prefix before v, crosses v→u, then puts the complement in the increasing suffix after u. All 32 binary decisions are still available: compositeness did not break the construction.
* **Ordered join on 33 vertices.** An eight-vertex tournament with adjacency rows [44,21,216,210,193,30,163,35] (bit j is the arc to j) has 641 paths. A 25-vertex tournament with a transitive spine and one apex, contact word 01010101(1001)^4, has 6,700,417 paths. Here 0 means the apex beats the spine vertex. Both are strong: the first by the prime-count SCC rule below and its nontrivial order without singleton SCCs (or direct reachability); the second by the first 0 and last 1, which close a spanning cycle. Point all cross arcs from the first to the second. Every path is then exactly a concatenation of two internal Hamiltonian paths. There is no graph edit preserving all near-seam paths claimed between the two realizations.

For the cofactor, keep z as the binary value accumulated from the zeros, appending a bit b by z→2z+1−b. A 1 contributes the current z and one more if preceded by 0. The eight-letter prefix gives (H,z)=(117,170). Each 1001 block takes (H,z)→(H+9z+4,16z+6). Four blocks give the cofactor exactly. The ordered two-cover readings including empty slots are different:

    Q(strong seam) = 4·2³²−2+2·3³² = 3,706,057,557,572,864
    Q(ordered join) = 8744 · 180947169284 = 1,582,202,048,219,296.

Thus wrapping either witness again with the same reader separates them. The 33-vertex comparison is an upper bound, not a claim of minimum order for F₅. The first factor really has minimum order eight: the replay checks every normalized order-seven tournament and its maximum is 189; smaller witnesses could be padded by singleton ordered joins. It also excludes **any one-apex transitive-spine witness for 641**, regardless of padding: trim initial 1's and final 0's without changing H; a productive spine of length L has at least 1+2^(L−2) paths by the extreme pair alone, and the replay checks all remaining words for 641. Euler's expressions for 641 are arithmetic, not direct rules for one seam: H=625 with Q=16 is impossible (Q≥2H), and H=1 forces a transitive core with Q an exact power of two, not 640.

## Euler's carry in an actual path grid

The inherited arithmetic observation writes the factors as 1+2⁷·5 and 1+2⁷·52347. Their internal odd coefficients sum to 52352=409·128. The ordered join makes this formula a literal path decomposition. Mark one path of each component. Remove the marked row and column from the Cartesian grid; what remains is a rectangle of 640 by 6,700,416 path pairs, with one distinguished corner and two fringe strips.

Pack each unmarked list into groups of 128. The interior is 5·52347=261735 Cartesian packets of 128² paths. The two strips have 5 and 52347 groups of 128 paths. Neither strip alone partitions into packets of 128²; together they make 409 packets. One mixed packet suffices (all 5 short-strip groups and 123 long-strip groups), and at least one is necessary. Thus the total number off the distinguished corner is

    (261735+409)·128² = 262144·2¹⁴ = 2³².

This is an explicit replay of the complementary Euler residues at the level of path sets. It is not a claim that the seam's bit flips survive a bijection to the rectangular product: toggling one subset bit gives the connected 32-cube on the nondistinguished seam paths, while the corner path is isolated in that marked switch relation. The resulting graph with exactly one isolated vertex and nontrivial edges cannot be a Cartesian product of two graphs of order >1: an isolated vertex in the product forces one in each factor, and an edge in a factor then makes an additional component, or isolated vertices multiply if both are edgeless.

## General all-order structural test

In a tournament the strongly connected components are ordered; its Hamiltonian paths factor exactly into their internal paths. A nontrivial strongly connected component has a spanning directed cycle, producing distinct Hamiltonian paths by taking all starting vertices. Thus an H-prime tournament has precisely one nontrivial component; a tournament with distinct semiprime H=pq either has one nontrivial component of count pq or two carrying p and q. Consequently F₅ is the first Fermat rung known here to admit two genuinely path-bearing SCCs, whereas every prime rung allows only singletons outside one such core.

In the two-component realization the global usage of an internal arc is its internal usage multiplied by the other component's count. Boundary arc usage equals terminal_count(x)·initial_count(y); every vertex of each strong component occurs as a start and an end, so the maximum boundary usage is at most (p−1)(q−1). In particular **no arc of any two-strong-component pq witness can occur in all but one path**. The strong Fermat seam has exactly such an arc. This is a path-incidence certificate of the structural difference, independent of the graph sizes in this packet.

The takeaway for a universal selector is to test whether a numerical factor gives a *physical ordered-join option with its own continuation*, rather than assuming it edits a strong witness into a factorization. At F₅ both options now exist and the port readings quantify the difference. For another semiprime Fermat rung the seam is automatic; the factorized option requires physical prime-factor sources. Run replay.js for the exact witnesses, primality, and finite exclusions.
