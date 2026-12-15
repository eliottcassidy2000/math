# Four tags already defeat the nine-clock's one-partner observer

The [three-tag mixed excursion](https://github.com/eliottcassidy2000/math/blob/f03d960be8f102ba4824e4b5216936c41bc34be7/research/paley-nine-mixed-excursion-exact-partner-return.md) erases parity and nevertheless has all its total-variation signal in one specified partner. Here take four tags on each shore, choose a uniformly random two-pair switch at each step, start at the identity matching, condition on the first switch entering mixed, and then stop at the first clean return. The duration is not observed.

The return is central on S4. In the conjugacy-class order identity, transposition, three-cycle, double transposition, four-cycle, its **class masses** are
```
(161047, 437330, 390456, 128429, 242602) / 1359864.
```
The full TV gap from uniform is 33625/226644. The optimal event is exactly “at least two named partners survived” (identity or transposition). Reading one specified partner gives gap 10/99; reading its survival **and parity together** still gives exactly 10/99. Thus sending those two bits through the four-vertex selector does not carry the full four-tag signal. Indeed one of the even cells mixes the identity's positive excess with negative excess from three-cycles fixing that specified tag.

The clean return eigenvalues in irreducible orders [4],[31],[22],[211],[1111] are
```
1, 40/297, 7/101, 2/51, 0.
```
If direct clean steps are also allowed, the embedded clean-to-clean chain instead has eigenvalues 1,139/594,7/202,−5/34,−1/2. Parity being fair is still exactly true for excursions; it is the rest of the clean distribution that changes.

## A small exact absorption calculation

There are 105 perfect matchings on eight labeled vertices. Simultaneously relabel the four labels on both shores by the same permutation. This preserves the identity start and the clean set. It gives 12 orbits, seven mixed and five clean. A graph edge changes the two chosen matched pairs to either other pairing, giving 12 outgoing switches; quotient entries count moves, not merely adjacency. The resulting matrix in the replay's ordering is
```
0 4 4 0 0 2 2 | 0 0 0 0 0
2 2 0 4 4 0 0 | 0 0 0 0 0
1 0 1 4 4 0 0 | 0 0 0 1 1
0 1 2 2 3 0 2 | 0 0 1 0 1
0 1 2 3 2 2 0 | 0 1 1 0 0
1 0 0 0 8 0 1 | 1 1 0 0 0
1 0 0 8 0 1 0 | 0 1 0 1 0
```
These are the seven mixed rows; clean columns are in the stated class order. The identity has six mixed switches, all into the sixth mixed row (zero-based index 5). Write B for the mixed block and C for the clean block of these rows. The matrix of class masses from mixed starts satisfies (12I−B)U=C; invertibility follows from almost-sure absorption in the finite connected graph. The exact replay enumerates the orbits, builds these rows and solves this rational system. Dividing the central character sum by the irreducible dimension gives each displayed eigenvalue. Direct steps are uniform transpositions and occur with probability 1/2, giving the second spectrum.

The uniform class masses are (1,6,8,3,6)/24. Only the first two actual masses exceed those. For a named survival bit, each class contributes in proportion to its number of fixed points divided by four; on the four cells indexed by parity and that bit the signed differences have signs (−,+,−,+). Therefore adding parity does not improve the one-bit TV. An observer allowed to query specific survival bits needs all four queries in the worst case to decide the optimal event with zero classification error: an adversary can leave exactly one positive among the first three questions, and either fourth answer is compatible with a permutation (one fixed label permits a three-cycle, two permits a transposition). This is not an efficiency lower bound for other physical reads or for arbitrary single-bit observables.

This is a general-size boundary for the [paired partner clock and four-vertex selector](https://github.com/eliottcassidy2000/math/blob/70ba6377fb4b5ce2d6f8b3032a020db0d459f6b2/research/gauss-toothpick-partner-clocks-four-vertex-hamilton-family.md) and for the two-shore lumping: parity remains a correct read, but the high-resolution likelihood has already changed at four tags.
