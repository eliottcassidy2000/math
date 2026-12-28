# Degree 57, uncolored cliques and the two roots modulo 71

**OPEN.** I have neither constructed a degree-57 Moore graph nor proved nonexistence. The exact remaining problem can now be stated as a local condition with no hidden colors.

> Choose 53 branches of 56 points and one perfect matching between each pair of branches. Require the resulting graph $L$ to have girth at least five. In a new graph $M$ join points in different branches that have neither a direct nor a two-step route in $L$. Can every edge of $M$ have at most 57 common neighbors while $M$ has no induced five-tip star with at least three tips in one branch?

**PROVED.** A yes answer is equivalent to existence. Each point of $M$ has 208 neighbors in 52 groups of four. The [local argument](STARS.md) partitions them using unique contacts with a third group. It suffices to test centers on seven branches or, with a further pair-count bound, on one branch. A single transposed matching in the local example shows why reaching every group does not ensure consistency.

## What forces the four classes

A line means a 53-clique of $M$. The [previous criterion](../moore57_local_20261227/EXTERIOR.md) required a partition of the edges into 224 lines organized in four parallel classes. [Uncolored recovery](COLOR.md) now deduces the classes from **any** such edge partition. First it recovers a cubic graph $D$ on the lines by counting whole lines contained in the deficits of other lines. A count above 12 must be 53, and $52>4\cdot12$ forces these whole lines to cover each deficit. With $N$ the line incidence matrix, the class matrix is exactly
$$
                        P=56I+J-N^tN-D-D^2.
$$
Its four blocks are forced. This gives all 218 erased tables, up to naming erased branches and their slots.

Two further sufficient tests use $51\le\lambda\le57$ on edges and $\mu\le12$ on nonedges, where both count common neighbors.

| Additional information | Conclusion |
|---|---|
| [153 distinct lines](PARTIAL.md) | Completion is forced. Any remainder after filling points with three known lines would cost at least 72 missing lines. |
| [77 distinct lines and at most four contacts from any outside point to a line](TWO.md) | Completion is forced by also filling points with two known lines. |

With [five branches erased](ERASURE.md), the 52 retained branches give a different test. After recovering 280 lines in five parallel classes, two whole lines in a single deficit force all ten internal matchings. Whether that witness is automatic remains open here.

## What the Fibonacci coordinate does

The [earlier exchange theorem](../moore57_local_20261227/EXCHANGE.md) gives an actual swap between the 14 and 56 eigenspaces on a doubled $E_7$ tree. Its determinant $-71$ supplies the characteristic. A singular compression without the eigenvector condition remains insufficient. The [earlier hostile charts](../moore57_six_20261227/README.md) also caution against treating legal marked tables as consistent external data.

* [Hidden coordinates](E7.md). For every such exchange on a completed exterior, at least three coordinates per erased class and 18 jointly are nonzero. The most frequent residue on the ends and common neighbors of an edge recovers the value of its line with margin at least two. A 38-exchange construction uses a forest of omitted labels.
* [Five exchanges](FIVE.md) with auxiliary readings recover at least 154 lines. This supplies the input to the 153-line test.
* [One exchange](ONE.md) suffices by closing both internal neighbors and intersections. A proper closed set has $s\le17$ lines per class and a strict enlargement has $s'\ge3s+3$. The stars of both ends of a retained edge already force $s\ge5$. One more point outside their closure forces all 224 lines. The tree can be chosen with one preliminary four-slot reading. Without scouting, the specified random placement stalls with probability below $1/508$ on a completable exterior.
* [The exact field test](FIELD.md) characterizes these proper sets on the exterior alone, conditional on completion. The obstruction plane has root vectors $(g,11v)$ and $(g,-4v)$. A permutation preserving the exterior and erased sides cannot exchange their directions. The doubled tree supplies vectors with equal erased coordinates instead. A rational kernel search can replace the auxiliary reading.

The local incidence and [redundant path](../../../00-navigation/META-PATTERNS.md#use-redundant-paths-as-detectors) principles meet here. Passing from one edge to one count loses its owner. The plurality, closure and final edge partition recover and check that owner. No existence claim follows from a probability conditional on successful completion.

## Decoder and checks

Use `decoder.extend(tables)` in [decoder.py](decoder.py). A key `(i,j)` with $0\le i<j<53$ gives the 56-entry list of images in branch $j$ of slots 0 through 55 in branch $i$. All 1,378 tables are inputs. The procedure either raises `Rejected` on a failed necessary condition or returns all 1,596 tables and checks the full short-route condition. A malformed table raises `ValueError`.

[The decoder controls](check_decoder.out) test a size-2,968 incidence system over $\mathbb F_7\times\mathbb F_8$ with 53 first-coordinate values. The signed test realizes both zero triples, recovers the 52 touched lines and obtains all 224 by intersection closure. This is an incidence example only. It has no supplied exterior $L$ or internal cubic graph. The separate uncolored reconstruction and route checks run on all 1,050 choices of a root and two erased branches of the Hoffman–Singleton graph. This tests the formulas directly in that example, outside the strict general inequality of the uncolored theorem. Neither test is a degree-57 end-to-end positive example.

The proofs use ordinary mathematics with [finite checks](check_stars.out). No formal verification is claimed. From this directory, with Python 3.10 or later and the earlier repository helpers, run

~~~sh
set -eu
d=$(mktemp -d)
for f in check_*.py
do
    python3 -B "$f" > "$d/replay"
    diff -u "${f%.py}.out" "$d/replay"
done
LC_ALL=C shasum -a 256 -c SHA256SUMS
~~~
