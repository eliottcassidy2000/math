# The square-sum 3+1 face and its ternary lifts

This extends the [square-sum rank shelf](MIXED-SIMPLEX-BASES.md), the [protected \(23\to25\) matching](HEXAGONAL-RANK36-MATCHING.md), the [four-vertex tiling atom](../chanpak_mahler_backward_port_20261205/six-contacts-four-vertex.md), and the [rank-36 flow chart](../pollock_gauss_circle_gap_spectrum_20261129/KURATOWSKI-RANK-36.md). [Replay](three-one-replay.mjs) checks the small square graphs, the two port tests, and the four Collatz words.

## 1. Why 15,16,17 are one episode and 23 is another

Write \(Q_n\) for the square-sum graph on \([1,n]\). At \(14\) there are three leaves. Adding 15 joins 1 and 10, removes 10 from the leaf list, and makes a connected unicyclic graph with one Hamilton path, endpoints \(8,9\). Vertex 16 attaches just to 9, transporting that endpoint to 16; vertex 17 attaches just to 8, transporting the other endpoint to 17. No new choice of path has appeared: the three graphs have the same unique route with endpoint extensions. Vertex 18 attaches to 7, which was not an endpoint, and now there are three leaves, \(16,17,18\). The route is blocked.

From 19 onward an added vertex \(v\) in this window has two neighbors \(a,b\). There is an exact handoff criterion: either an old Hamilton path has endpoint \(a\) or \(b\) (append \(v\)), or the old graph has two disjoint covering paths with endpoints at \(a,b\) on **different** paths (join through \(v\)). The second test can be performed by placing a marked virtual edge \(ab\) and requiring it in the spanning path. At \(23\) the port pair is \(2,13\); \(Q_{22}\) has no path but exactly three such covers. At \(24\) the port pair \(1,12\) fails both tests: neither is an endpoint of a path in \(Q_{23}\), and its marked virtual edge completes no path. At 25 the pair \(11,24\) works. There are ten paths in \(Q_{25}\), none with endpoint 25 or 24; with 18 as entry they pass through \(11,25,24\), followed by 1 in four paths and 12 in six. This separates the one isolated return from the settled path phase. [Earlier path and cycle thresholds](https://oeis.org/A090461).

The exact counts up to reversal at \(14,\ldots,25\) are \(0,1,1,1,0,0,0,0,0,3,0,10\). The three paths at \(23\) are not arbitrary. All share a **20-edge skeleton** of three disjoint corridors:
\[
(18,7),\quad (9,16,20,5,11,14),\quad
(2,23,13,12,4,21,15,10,6,19,17,8,1,3,22).
\]
Complete it with \(7\!-\!9\) and \(14\!-\!22\). Independently ask to change the first to \(7\!-\!2\), or the second to \(14\!-\!2\). Either alone works, and doing neither works. **Both conflict at port 2**, whose retained edge to 23 would give it degree three. Thus the three exits (entry 18 fixed) are 2,9,22, with exactly one path per exit.

This makes a literal marked 3+1 face shared with the four-vertex tournament. Fix \(1\to2\to3\to4\) and \(1\to4\); use the two other chord bits. Complement both bits relative to the two repair requests. The illegal square-sum corner is then \(00\), corresponding to the transitive tournament; the three legal corners correspond to the two source/sink triangle types and the strong type. Exchange of the two bits acts the same on the square. This transports the marked switch square and the predicate “legal here.” It is not a graph isometry of the three corridors or an equality of Hamilton counts. The marked swap polynomial is \(1+u+v\), not \((1+u)(1+v)\): the missing \(uv\) term records the shared port.

## 2. The signed Collatz table picks out the same small window

Use the one-division shortcut \(C_\epsilon(x)=(3x+\epsilon)/2\) on odd inputs and \(x/2\) on even inputs, with \(\epsilon=\pm1\). For inputs \(2a-1,2a,2a+1\), the even input maps to \(a\); the two inward odd choices (plus on the left, minus on the right) map to \(3a-1,3a+1\). The outward choices map to \(3a-2,3a+2\).

At \(a=8\) this is not just a similar shape. The inputs are exactly \(15,16,17\); the inward choices produce **23 and 25**, and the middle halves to **8**. The four signed outputs are \(22,23,25,26\), three square-sum successes and one failure. In the order left-minus, left-plus, right-minus, right-plus it is the same Boolean face with \(00\) missing, and the inward choices are the opposite corners along the retained diagonal. At \(a=7\), the outputs are \(19,20,22,23\), with only the last working. At \(a=9\), all four work. Thus the 3+1 occurs just once between a one-choice row and an all-choice row on this local clock. Knowing the affine Collatz step alone does not prove that the square-sum paths exist.

The triple also uniquely survives a Pythagorean test: halve the middle \(2a\) and use \(2a-1,a,2a+1\) as proposed sides. The required equality is \(a^2=(2a+1)^2-(2a-1)^2=8a\). Its only positive solution is \(a=8\), giving \(15,8,17\). So the numerical handoff \(15,16,17\leadsto23,25\) is singled out by an exact side-length condition.

## 3. A real 7→21 lift, and what the Chan–Pak comparison does not give

On odd positive inputs, write \(x\mapsto(3x+\epsilon)/2^{v_2(3x+\epsilon)}\). The four known nonzero integer Collatz cycles, reflected to the minus map for the negative side, give:

| sign and minimum | Odd cycle length | Sum of division exponents |
|---|---:|---:|
| plus, 1 | 1 | 2 |
| minus, 1 | 1 | 1 |
| minus, 5 | 2 | 3 |
| minus, 17 | 7 | 11 |

The 17 cycle is \(17,25,37,55,41,61,91\) with exponents \(1,1,1,2,1,1,4\). These are direct iteration checks, not a classification that rules out other cycles.

Retain a sheet \(s\in\mathbb Z/3^j\) and add the division exponent at each step. On return to the base vertex the sheet has shifted by the sum in the table. The period is \(L\cdot3^j/\gcd(3^j,\sum v_2)\), for a base odd cycle of length \(L\); there are \(\gcd(3^j,\sum v_2)\) such cycles over that base cycle. Thus 17 gives exact periods **7,21,63,…** as sheets are added, while at the first three-sheet lift the 5-cycle stays split into three distinct 2-cycles. Three of the four observed base cycles advance the sheet mod 3, one (minus 5) does not. This second 3+1 classification is different from the split by sign, whose singleton is plus 1.

The [Chan–Pak spectrum question](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17) uses 7 and 21 as missing **path totals**, not periods. An exact transport in that setting is the *ordered join*: it multiplies the Hamiltonian total by 3 when the second factor is a directed triangle. Thus any witness at 7 would produce one at 21, not conversely. This multiplicative link does not transfer the two missing counts from the square-sum port face or from the Collatz lift. There is also a local Collatz contrast: the minus odd input 5 maps to 7, whereas no odd input maps to 21 under either sign, since all odd-branch outputs are nonzero mod 3. These are different mechanisms even though they meet at those two numbers.

## 4. Compose the microcosm without pretending the readouts coincide

**Serial composition.** Take disjoint copies of the 23-cell. Join each of the three exit ports of a copy to the fixed entry of the next; start at the first entry and finish at an exit of the last copy. Any spanning path must traverse the copies in order: the cut to the next one is incident to just its entry, which cannot be revisited. Each copy contributes exactly one path per chosen exit. Hence \(b\) copies have \(3^b\) marked paths with switch enumerator \((1+u+v)^b\). At \(u=\lambda/b,\ v=\mu/b\) this converges to \(e^{\lambda+\mu}\), whereas evaluating at 1 gives the exact discrete power. This is an abstract port-graph construction.

One can also realize any **chosen** word of exits as an actual square-sum path on a subset of the positive integers. Scale successive copies by sufficiently large even squares. If the previous exit is \(p\) and the new entry is \(q>p\), both divisible by four, set \(D=(q-p)/4\) and choose a bridge \(z=(D-1)^2-p\). Then \(p+z=(D-1)^2\) and \(q+z=(D+1)^2\). By taking the new scale large, make its entire copy disjoint from earlier labels and make \(z\) exceed all labels used so far. This construction does not claim consecutive labels, absence of unintended square edges, or one induced square-sum graph simultaneously realizing all words.

**Rank flow composition.** Now label each legal local state by a ternary symbol (the illegal fourth state is not a symbol). On \(s\times p\) cells, \(s=3^j,\ p\in\{5,7,19\}\), require every row and column sum to vanish over \(\mathbb F_3\). Any upper-left \((s-1)\times(p-1)\) rectangle extends uniquely by the margins. For \(s=3\) this gives:
* \(p=5\): rank 8, period label 15;
* \(p=7\): rank 12, period label 21;
* \(p=19\): rank 36, period label 57.

This is literal classification of **compatible arrays** of the three boundary choices, not of Hamiltonian tours with a new global adjacency constraint. The construction composes: replace \(s=3\) by \(3^j\). Over \(\mathbb Q\), the simultaneous cyclic row and column shift on the zero-margin integer lattice has characteristic polynomial \(\prod_{i=1}^j\Phi_{p3^i}(X)\). The old order-\(p\) mode is removed by the row mean, unlike in the earlier cumulative relay. Over \(\mathbb F_3\), the row-augmentation shift is a single unipotent Jordan block of size \(3^j-1\); the three primes here have 3 primitive modulo \(p\). Thus the minimum polynomial is \(\Phi_p^{\,3^j-1}\): the rational spectral factors are glued, not independently selectable in characteristic 3.

One can count the actual periods in this finite phase space. If the period lacks \(p\), the array is zero, since a nontrivial cyclic column shift would force each row constant and then the row sums force zero. For periods dividing \(p3^i\) with \(i<j\) the rows repeat a block of \(3^i\) rows, making the column sums automatic in characteristic 3. The dimension of these fixed arrays is \(3^i(p-1)\). At full period bound it is \((3^j-1)(p-1)\). Consecutive differences of the powers of 3 count arrays of exact periods. For instance \(3\times7\) has \(3^6-1\) states of period 7, and \(3^{12}-3^6\) of period 21: **25,272 actual 21-orbits**. The corresponding \(3\times19\) exponents are 18 and 36. This gives a genuinely expanding microcosm with counted collisions, returns, and phase constraints, without requiring the square-sum, tournament, and Collatz readouts to be identical.
