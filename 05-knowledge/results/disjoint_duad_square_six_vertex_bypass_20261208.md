# The opposite-pair square, the four gains, and the two bypass losses

This continues the [four-class reciprocity square](chanpak_reciprocity_pentagon_gate_20261205/README.md) and the [marked 17-path deck](seventeen_fermat_deck_two_flip_hinge_chanpak_20261208.md).

## Which disjoint pairs give all four classes?

A *duad* here is a marked unordered pair of vertices. Choose two disjoint duads \(A=\{0,1\}\), \(B=\{2,3\}\), keep the four inter-duad arrows fixed, and reverse the two internal arrows independently. The inter-duad data are a \(2\times2\) binary matrix with entry 1 for an arrow from \(A\) to \(B\). Up to swapping within duads and exchanging the duads (which transposes and complements the matrix), there are exactly four cases. The table gives representatives and the multiset of path counts.

| Inter-duad pattern | Representative | Corner \(H\)'s | Classes hit |
|---|---|---|---:|
| Uniform | 00 / 00 | \(1,1,1,1\) | 1 |
| One outlier | 10 / 00 | \(1,3,3,5\) | 4 |
| Stripe | 11 / 00 | \(1,1,5,5\) | 2 |
| Checkerboard | 10 / 01 | \(5,5,5,5\) | 1 |

Reduce by the number of ones (complement exchanges 0 with 4 and 1 with 3), and at two ones distinguish incident versus diagonal cells. For a direct table replay, orient the two internal duads each way and count the permutations whose adjacent comparisons agree. Isomorphism classes at order four are distinguished by sorted outdegrees: 0123, 0222, 1113, and 1122. Thus **all four classes occur iff the four cross-arrow bits have odd parity**. The two middle three-path corners are not the same class: one is triangle-plus-sink, the other source-plus-triangle.

## Exact four-vertex route ledger

In the interleaved realization use forward order \(0<1<2<3\), switching \(02\) and \(13\). The path appearances are:

| Orders | Corners in which they occur |
|---|---|
| \(0123\) | all four |
| \(1203\) | \(10,11\) |
| \(0312\) | \(01,11\) |
| \(2013\) | \(10\) only |
| \(0231\) | \(01\) only |
| \(2031,3120\) | \(11\) only |

The two individual switches offer four new orders altogether. At the common terminal corner two of those four are gone, and two new orders replace them. Therefore a single edge of this literal square is not a \(+4,-2\) path trade; on either second leg it is \(+3,-1\), and on the diagonal it is \(+4,-0\). The four orders that read **both** duads are \(2013,0231,2031,3120\), with respective mixed signs \(-,-,+,+\). This is the route-level cancellation behind \(1,3,3,5\). More generally for any order-four disjoint-duad square, paths reading both duads consist of the two duads as blocks with a bridge arrow. Each cross arrow, whichever way directed, yields exactly one such path in the bidirected-duad model. The sign is the same if the bridge reverses and the whole path is reversed, because both duad signs reverse together. The four bridge positions form a signed checkerboard, always two plus and two minus. Thus the second difference of \(H\) vanishes for **every** disjoint switch square at order four, whether or not it visits all classes; the one-outlier test is the additional structure.

The old 17 deck retains a tag for the corner. The 12 four-vertex path presentations are supported on seven untagged orders with copy sizes \(4,2,2,1,1,1,1\). The four three-vertex presentations are supported on three untagged orders with sizes \(2,1,1\); the two-vertex one adds a singleton. Forgetting the tags therefore leaves 11 orders, not 17.

## A literal six-vertex lift with the requested \(+4,-2\)

Use the forward order \(0,\dots,5\) with \(05\) reversed. Switch \(e=03\) and \(f=14\). They are disjoint, and on \(\{0,1,3,4\}\) the square is the four-class square above. On the whole board its heights in \(00,10,01,11\) order are \((17,19,37,37)\). In the move \(00\to10\), the four gains are
\[
123045,\quad130245,\quad230145,\quad301245,
\]
and the two losses are \(124503,125034\). The first switch gains two net if \(f=0\), but gains zero net if \(f=1\).

The loss of gain has a clean physical mechanism. Keep both duads temporarily bidirected and compress a path reading them both by deleting 2 and 5. All the paths involved in the mixed difference are as follows:

| Compressed order | Full orders | Sign |
|---|---|---:|
| 3014 | 230145 | \(-\) |
| 0341 | 034125, 250341, 503412 | \(-\) |
| 3041 | 230415, 302415, 304125 | \(+\) |
| 4130 | 413025 | \(+\) |
| 4103 | 241503, 412503 | \(-\) |

Indeed orders not using both duads cancel across corners; each surviving order imposes the orientations of both, contributing positively for 00/11 and negatively for 10/01. The four legal compressed orders have four positive and four negative lifts in this example, so they still cancel. The last two are **bypasses**: their compressed bridge \(1\to0\) does not exist on the local board, but its lifted route can pass through 5 using the wrap \(5\to0\). These two paths are the entire mixed response \(-2\). This is the precise relation: the four-class selector is a restriction of the larger board, while the two-path interaction comes from legal routes the restriction cannot see.

Neither scalar condition implies the other without the marked restriction. Keep the same \(+4,-2\) first reversal \(03\) but choose \(12\) as the second duad instead. The whole-square heights become \(17,19,17,19\), and the compressed square on \(\{0,1,2,3\}\) hits only two classes (the stripe case). Conversely a four-class square on only four vertices has no \(+4,-2\) edge, as above.

## A one-vertex transfer rule

The deviation can arise already at order five. For the forward-interleaved four-class core and a single apex, let \(x_i=1\) if it beats core vertex \(i\). Using \(e=02,f=13\), the mixed difference divided by two is exactly
\[
(x_3-x_0)+(x_0-x_2)(x_1-x_3).
\]
One way to calculate is to read the eight orders composed of the two duad blocks. For each such order \(a b c d\), weighted by product of its two marked-arc signs, count insertions of the apex before \(a\), between \(b,c\), and after \(d\). The three tests are respectively \(x_a E_{bc}\), \((1-x_b)x_c\), and \(E_{bc}(1-x_d)\), where \(E_{bc}\) indicates the fixed bridge. Summing gives the displayed polynomial. The 16 apex contact masks give mixed responses \(-2,0,2,4\) with respective frequencies \(5,7,3,1\). Thus retaining the local square never justifies assuming zero response after adding an external vertex. The right recursive object records which outside contacts can route around the compressed bridge, not just the four local path counts.

Replay for both tables: enumerate permutations; each ordinary number is the count of those whose adjacent oriented pairs are present. For the six-vertex mixed table, permit both orientations only on the two marked pairs, then require adjacency of both pairs in the permutation.
