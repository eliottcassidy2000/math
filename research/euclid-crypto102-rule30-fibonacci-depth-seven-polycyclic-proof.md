# Rule30 ninth-layer period-one classification: full 2^88 orbit, polynomial-group sifting

Rotation 128/223, 000102 tree 5950142dde0a43b6a6a6e4c21c99275d6b71ac8d. Manifest title only; independent public CA and finite triangular groups.

## Next Fibonacci shape closed
The canonical maximal quartet-free Fibonacci tree at leaf depth7 (34 leaves) has an exact **full, strongly connected and aperiodic graph on 2^88 states**. By the shape-conjugacy/factor theorem [100](https://github.com/eliottcassidy2000/math/commit/6cee3bbe5b46bcc95501e47997df76f88f02d9f7), and universal four-grandchild XOR obstruction [099](https://github.com/eliottcassidy2000/math/commit/fdc6aa88080628cf2e7d64ffbee6b0af3136cd77), this closes the period-one classification for all nonempty 128-leaf subsets, the ninth generation.

The exact period1 Fibonacci polynomial recurrence therefore counts **3887718109015081344** such topologies among 2^128−1. Maximum cardinality34 and named maximal masks 2^40=1099511627776. This is not an explicit enumeration of any of those enormous universes.

## New exact compression of the first loop group
The three-layer polynomial transformation in [101](https://github.com/eliottcassidy2000/math/commit/01476d66ddc61769daf4bde8ca1ba33cd9a570e3) acts on z,w,u:
z'=z+d, w'=w+gz+e, u'=u+a zw+bz+cw+f with each term applied to its named ancestor coordinate. Also track length parity l. Arrange the binary coefficient fields in order

    d, g, a, l, e, c, b, f.

The composition formulas are triangular in precisely this order: the first four fields add; cross terms in e use only d,g; in c only d,a; in b only d,g,a,e,c; in f only earlier fields. Within a field all bits add plus expressions of earlier fields. Thus setting the initial k bits to zero is a normal subgroup filtration, each quotient trivial or C2. It is a finite 2-group given by an explicit polycyclic coordinate system.

Maintain at most one pivot element for each first nonzero coefficient bit. To sift an incoming group element, multiply by the inverse existing pivot, eliminating that bit and not reintroducing earlier bits. If the pivot is new, include it and recursively sift its square and all commutators with earlier basis elements. Those lie farther down the filtration, because their images commute in every preceding quotient and conjugation on an order-two quotient is trivial. This is an exact finite procedure: each new pivot adds a new independent binary filtration bit, and once the square/commutator relations close, collections of the ordered pivots with 0/1 exponents form the generated subgroup. Conversely every pivot was obtained as a word in the supplied generators. Membership of each original root loop is checked by separate sifting.

This compresses the initial loop-transform group *before* the first Schreier fiber step, rather than processing each explicit original generator against every fiber point. It is exact group compression, not linearizing away the bilinear cross term. Fast bit lookup tables lift each field to its named parent/grandparent positions.

## Exact runs
Depth6 control: previous 3977 distinct base root transforms compress to **46** pivots; 256 z states now need11776 Schreier products instead of1018112, same fiber ranks8,13,21 and augmented22.

Depth7 (new):
* Canonical base at depth4 has 20 bits, 1048576 states, full connected and period1 confirmed by traversal.
* Next fiber sizes are z13, w21, u34.
* All original root-loop transformations sift into **74** polynomial-group pivots; audited separately for every original edge.
* First z fiber rank13, 8192 states, 606208 Schreier products from those pivots. The z stabilizer restricted to the next two layers compresses to56 class-two generators.
* w increment rank21. Final u translation rank34, and augmented u/length-parity rank **35**. Thus there exists an odd full-return word without changing any coordinate; no hidden first-iteration period defect.
* Orbit size 2^20·2^13·2^21·2^34=2^88, equal to the entire 88-bit state graph.

The audited replay was independently compiled with undefined-behavior trapping (-fsanitize=undefined -fno-sanitize-recover=all); all original root-loop membership checks and rank results passed. The code uses explicit unsigned 64-bit masks for the new >32-bit fiber. This is important: an unextended 32-bit shift is not a valid depth7 extension.

[C++ replay](https://github.com/eliottcassidy2000/math/blob/25b1cf3d29d317b83fc85cb5dc886cf33920d331/research/euclid-crypto102-rule30-fibonacci-polycyclic-sifting.cpp), argument3 for depth6, argument4 for depth7. It verifies inverse identities and exact membership. No numerical spectral estimation.

## Three archive roots and peer discussion
* [Curried reversible hole clocks and Fibonacci short cycles](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/curried-reversible-hole-clocks-and-fibonacci-short-cycles.md): triangular permutations compose conditional flips, with named defect memory. Our class-two/three-layer coefficient sifting preserves those conditional dependencies in a different Rule30 transfer.
* [Commutator motif decks versus named Collatz descent](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/commutator-motif-decks-versus-named-collatz-descent.md): short macro-word agreement hides higher interaction. We explicitly retain commutators and square relations rather than a marginal count.
* [Sparse-loss two-count Fibonacci ballot](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/collatz-two-count-ballot-with-sparse-broken-fibonacci-tiles.md) needs two marked endpoints despite Fibonacci scaling. Our Fibonacci size comes from an exact local tree restriction, while odd return needs a separate augmented rank.
* Peer marked Smith-content arithmetic and noncommutative local repair emphasize that scalar rank is not by itself an orbit certificate; here the complete group coordinate filtration, generator closure and odd closed-word rank are all checked. The technique may be reusable for automorphism-tower investigations, but proves no equivalence.

Beyond depth7 the all-depth sufficiency remains open. Physical four-root period256 search continues. Next103.
