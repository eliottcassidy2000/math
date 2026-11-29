# The 105 boundary: a Monster pentagon, a hidden tournament, and a convergence model

**PROVED / FINITE-EXACT.** The proposed prime blocks are the prime supports of the Baby Monster and Monster, followed by two different ranges of primes absent from the Monster. The numeral 11 is also a genuine alternative bridge in a chordless Monster class pentagon. The tournament version of 105 separates 50 visible arcs from 55 hidden arcs; there are two globally different directions that a complete four-anchor read cannot distinguish.

## 1. The prime partition and the 11 bridge

The order factorizations from the [Monster ATLAS](https://brauer.maths.qmul.ac.uk/Atlas/v3/spor/M/) and [Baby Monster ATLAS](https://brauer.maths.qmul.ac.uk/Atlas/v3/spor/B/) give this disjoint partition of the first 25 primes:

| Role | Primes |
|---|---|
| Core, shared | 2, 3, 5, 7, 11, 13 |
| Other shared | 17, 19, 23, 31, 47 |
| Monster only | 29, 41, 59, 71 |
| Neither, below 71 | 37, 43, 53, 61, 67 |
| Neither, above 71 | 73, 79, 83, 89, 97 |

The first two rows form the 11-prime support of the Baby Monster; four more primes give the 15-prime Monster support. The other two rows fill the interior gaps and the tail, respectively. This is a set partition, not a statement that \(\{4,2,5,3,7,13\}\) is a list of primes or a valuation vector.

Using the centralizer \(C_M(2A)=2.B\), the six core valuations in order \(2,3,5,7,11,13\) of \([M:2.B]\) are
\[
 (4,7,3,4,1,2).
\]
They sum to \(21\). Away from the core there are precisely four extra units, one for each Monster-only prime. Thus \(\Omega([M:2.B])=25\), where \(\Omega\) counts multiplicity. Removing its single factor 11 gives 24; the ratio \(|M|/|B|\) instead has 26. Even the core alone splits into two valuation budgets of ten at \(\{2,7,13\}\) and \(\{3,5\}\), plus the single 11. This split follows from the published orders; it is not an identification with the 11+4 dimensions of the tournament code.

**A class-sensitive cycle.** Make a graph of conjugacy classes with an edge between two classes of coprime orders \(a,b\) if an element of order \(ab\) has power-down classes equal to that pair. Equivalently the classes have commuting representatives. In the [Monster power-up table](https://brauer.maths.qmul.ac.uk/Atlas/v3/spor/M/) there is a chordless pentagon
\[
 4A \xleftrightarrow{44A}11A\xleftrightarrow{22A}2A
 \xleftrightarrow{26A}13A\xleftrightarrow{39B}3C
 \xleftrightarrow{12D}4A.
\]
Indeed \(4A\) and \(2A\) are not coprime; \(4A\) does not power up to order 52; \(11A\) has neither a 33-class with \(3C\) nor a 143-class; and \(2A\) and \(3C\) have disjoint order-six power-up lists. Passing to orders rather than classes conceals these obstructions. For instance \(52A\) does join \(4B\) to \(13A\).

The shortest displayed arc through 11 is \(4A-11A-2A-13A\); it is not a direct \(11A-13A\) bridge. Nor is 11 necessary: \(5A\) may replace \(11A\) in the same pentagon, with \(20A\) and \(10A\) as witnesses. The finite replay inspects all Monster classes of the seven specified orders \(2,3,4,5,7,11,13\). Among induced pentagons with five **distinct** orders, there are three on the order set \(\{2,3,4,5,13\}\) and exactly one on \(\{2,3,4,11,13\}\), with no others on these labels. Each edge certifies one commuting pair; it does not require the five pairwise certificates to come from one common set of representatives.

## 2. The arithmetic carry and the two exact counts of 105

The carry is
\[
 (105-100)(105+100)=5\cdot205=25\cdot41=2^{10}+1,\qquad
 2^{10}-10^3=24 .
\]
The first identity explains why 41 is read off from the difference of squares, and puts it in the Monster-only row. On the adjacent numbers \(105^2-1=2^4\cdot13\cdot53\) and \(105^2+1=2\cdot37\cdot149\), 53 and 37 instead come from the interior gap row. These identities use the prime partition without hypothesizing element orders from prime support. In fact the ATLAS centralizer of \(41A\) has order 41, so no element of order \(25\cdot41\) exists.

The positive triangular Fibonacci values \(1,3,21,55\), classified by [Luo Ming](https://www.fq.math.ca/Scanned/27-2/ming.pdf), are \(\binom{k}{2}\) at \(k=2,3,7,11\), and the same formula gives 105 at \(k=15\). That formula counts both arcs of a \(k\)-tournament and independent rooted triangle signs of the \((k+1)\)-tournament: normalize the root spokes and read the remaining pair signs. Thus \(1,3,21,55\) are also switch-invariant bit dimensions at orders \(3,4,8,12\).

There is a second combinatorial realization of 105: the number of perfect matchings on eight vertices is \(7\cdot5\cdot3=105\). Fixing the root partner partitions these into seven groups of fifteen. Each group is a six-vertex Pfaffian matching set, with the [Petersen indexing and 11+4 sign coordinates](../tournament_11_plus_4_petersen_pfaffian_20261129/README.md) on its six remaining vertices. They are overlapping subboards, not seven independent sets of tournament arcs. The same earlier six-vertex geometry gives \(2^{10}=1024\) rooted-switch signatures when parity is forgotten.

There is an additional group-theoretic check on fusion: \(21\cdot55=105\cdot11\). Class \(105A\) powers down to \(21A\) and \(5A\); the latter also powers up to \(55A\), and the [Baby Monster standard generators](https://brauer.maths.qmul.ac.uk/Atlas/v3/spor/B/) have product of order 55. But the union of those arithmetic supports cannot be one cyclic element of order 1155: its order-105 power would have to be in the unique \(105A\), whose centralizer has order 105.

## 3. Why 55 is exactly the missing information in the four-anchor view

In a 15-tournament, four anchors see the six arcs internal to the anchors and the 44 cross arcs. They cannot see the \(\binom{11}2=55\) arcs on the exterior. This gives a concrete decomposition \(105=6+44+55\). It is not enough merely to label all eleven exterior vertices uniquely.

Use the two [catalogued order-15 doubly regular tournaments](https://users.cecs.anu.edu.au/~bdm/data/digraphs.html). The rows in [McKay's data](https://users.cecs.anu.edu.au/~bdm/data/drtourn15.txt) are opposite up to an explicit relabeling. For an ordered quartet, record its six internal arc bits and the sorted multiset of four-bit exterior profiles. Exhaustive replay finds the same multiset of **664 signatures** in both converse types. Of these, 104 signatures uniquely label the eleven exterior vertices, and each still gives **12 or 20** distinct labeled completions of the unknown 55 arcs, half in each type. There are 630 resolving unordered quartets in either tournament, so merely resolving labels is not a test for the global direction.

There is also a short collision bound. In order \(4t+3\), distinct signed rows of a doubly regular tournament have dot product \(-1\). Sum the three equations for a given triple of rows. Outside the triple a column contributes \(3\) if the rows agree and \(-1\) otherwise. Inside the triple the total is \(-3\) for a cyclic triple, \(+1\) for a transitive triple. Thus the triple agrees on only \(t\) or \(t-1\) exterior columns, respectively. Setting \(t=3\), three distinct exterior vertices can never have the same four-anchor profile.

A fifth anchor distinguishes the converse types in 756 of the 3,003 unordered choices per type. Of the 630 resolving quartets, 490 can be extended this way and 140 cannot. In McKay's second row the anchor set \(\{0,1,2,3\}\) resolves the exterior, and adding 7 distinguishes the type. Both tournaments nevertheless have \(198{,}335{,}025\) Hamiltonian paths. Reversal implies equality even for the entire odd-cycle packing polynomial, so a path or pack count cannot expose this specific directional ambiguity. The signed fifth-anchor read can.

## 4. The actual Borel–Cantelli boundary

[PPVW](https://math.mit.edu/~poonen/papers/bounded-ranks.pdf), Sections 8.2–8.3, use a rank-tail weight \(H^{-(r-1)/24+o(1)}\). Against family count \(H^\alpha\), the exponent of the expected mass in the dyadic range \(H\asymp 2^j\) is \(\alpha-(r-1)/24\), subject to the model. Once this exponent vanishes, the power law alone does not distinguish convergence from divergence. If the mass at the boundary is comparable to \(j^{-\beta}\), the sum converges exactly for \(\beta>1\). Divergence does not by itself give infinitely many successes without a dependence estimate. In particular, the first few triangular Fibonacci values or the finite carry at 105 cannot change the analytic boundary.

There is an exact independent model built from the six-vertex switch geometry. Use independent uniformly random labeled six-tournaments. For trial \(j\) take a new block of
\[
 m_j=\left\lceil \frac{\log_2 j+\beta\log_2\log j}{10}\right\rceil
\]
packets, for sufficiently large \(j\). Require a chosen ten-bit rooted signature in each packet, leaving its parity free. The trial has probability \(2^{-10m_j}\asymp 1/(j(\log j)^\beta)\). Borel–Cantelli gives infinitely many hits almost surely exactly when \(\beta\le1\). Requiring one parity bit per **trial** only halves the probabilities and preserves the boundary. But requiring parity on **every packet** replaces 10 by 11 in the exponent, giving \(2^{-11m_j}\asymp j^{-11/10}(\log j)^{-11\beta/10}\); this always converges. So the extra bit can either be a harmless finite-scale filter or a change of exponent, depending on how often it is imposed. This is a controlled tournament model, not evidence that the elliptic-curve tail has any particular logarithmic correction.

Run `python3 atlas_and_arithmetic.py` and `python3 anchors.py`.
