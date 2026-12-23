# Taking pairs of Walsh completions gives the 39 chess readings

**PROVED for the marked construction below.** Let \(X\) be the
32 binary column dependencies of the normalized order-five connected
Walsh matrix. Let \(f\) read just the three tree coordinates. Replace
\(X\) by the ordered pairs
\[
           Y=X\times_f X=\{(x,y): f(x)=f(y)\}.
\]
The three spaces of names below are nested. Take the binary space
with those names as a basis. Write \(c(d)\) for the maximum
\(A_5\)-chain length in its affine group, with transitive kernels
and faithful actions on the orbits as in
[Theorem 1 on five-frames](quillen-five-frames-and-binary-matrix-ranks.md).

| Names retained | Dimension \(d\) | \(c(d-1)\) | \(c(d)\) |
|---|---:|---:|---:|
| \(x=y\) | 32 | 8 | 9 |
| \(x+y\in\langle p\rangle\) | 64 | 18 | 19 |
| All of \(Y\) | 128 | 38 | 39 |

Here \(p\) is the binary dependency on the sole odd-edge support.
In each row the dimension \(d-1\) deletes the single name \((0,0)\).
At the last row there is a maximal chain with its 39 alternating
quotients indexed by the 39 independent binary line readings.
The permutation used at 32 has a lift fixing every stage
of this chain. Acting separately on both names preserves the
grouping but can exchange individual steps. Losing \((0,0)\) costs the reading corresponding to
the endpoint 9 of the square-sum path. The opposite endpoint 8
indexes the outermost factor. Which rank is last is a marking.
The distinction between the last rank and the outer group is
part of the construction.

## The two additional bits

Use the [tree calculation](walsh-five-tree-completions-and-the-ninth-step.md).
Writing \(x=(a,b,c,d,e)\) in cyclic support bits recovers its
tree bits as \(f(x)=(c+d,e,b+c+e)\).
For \(p=10000,\ u=01110\), the kernel of \(f\) is
\(\{0,p,u,u+p\}\). Every pair is uniquely \((x,x+\delta)\)
with \(\delta\) in this kernel. The pullback of the torsion
quarter turn is
\[
           j(x)=x+(d+e)p.
\]
It fixes the tree labels and interchanges \(u,u+p\). It fixes
zero and \(p\). On each four-point fiber of \(f\) it is one
transposition. First act on both entries of a pair.

Group pairs by their common tree label and their difference
\(\delta\). Each group of four supplies four coordinate vectors
and their sum. These are a five-frame, since their only nonempty
zero sum uses all five. Every alternating permutation extends
linearly and faithfully. Thus there are \(8,16,32\) internal
factors in the three rows. The order bound from the cited theorem
is
\[
       c(d)=r+v_5(r!),\qquad r=\lfloor d/4\rfloor.
\]
The extra counts are \(1,3,6+1\) at the full dimensions. The
first row has the construction of the tree note. In the middle
row simply choose three disjoint five-sets among the fifteen
frames with the distinguished one omitted. The permutation \(j\)
preserves these sets since their differences are zero or \(p\).
The frames can be identified by translations on the first
coordinate by the unique lifts in \(W_2\) and then by resetting
the difference. With these identifications every inner permutation
of \(j\) is the same transposition. The names in the three rows
are nested. The groupings above the internal level may change.

## The six five-sets in the final row

Let \(b\) be the integer in \(0,\ldots,7\) with binary word
\(f(x)+100\). This translation puts the zero name at leaf four.
Assign a width to each difference by
\[
      0\mapsto0,\quad p\mapsto8,\quad u\mapsto2,\quad
                       u+p\mapsto4.
\]
Each frame now has a label \((b,w)\).

* Width zero indexes the rank reading at the leaf \(b\).
* Width \(2,4,8\) indexes the actual full diagonal marked at
  leaf \(b\) in the unique interval of that width containing it.
  Use the [prefix table](../05-knowledge/results/nim39_fraction_dynamics_20261210/KNIGHT-RANK-SEVEN.md).

This accounts for 32 readings. For every nonroot internal node
choose a group of five frames supported on its leaves as follows.

1. At a sibling pair \(a,a+1\), take widths two and four at
   both leaves, together with \((a,8)\). Do this for
   \(a=0,2,4,6\). Each pair now has three unused frames.
2. In each half \([a,a+4)\), \(a=0,4\), use five of the six
   remaining frames, sparing \((a,0)\).

The six disjoint five-sets leave exactly the ranks \((0,0)\)
and \((4,0)\) as spare frames. Here pairs of integers refer to
leaf and width. In particular the all-zero dependency pair lies
in the second spare frame. Each five-set supplies an \(A_5\) by
permuting its frames with the identifications above. Index it by
the aggregate of files in the left child of its node. Finally
let one more \(A_5\) permute the first five of the six groups
in the construction order, with fixed internal orderings. Index
it by the left-half file aggregate at the root.

This is a semidirect product with successive levels of
\(32,6,1\) factors. The last two levels have the usual action by
permuting entire blocks. Pass first to the kernel of the spare
\((4,0)\) factor, which is fixed by both higher levels. Remove
the top factor, then the six middle factors and then the other
31 internal factors. Each removal gives an alternating quotient.
Include all translations at every stage. For 127 names simply
leave three coordinates in the damaged frame without an internal
action and omit that first step. Both counts attain the upper bound.

The map induced by \(j\) exchanges widths two and four at every
leaf. On each sibling five-set this is an even permutation with
two transpositions. The two five-sets from the halves are fixed
pointwise. Thus on frame labels the permutation belongs to
the middle product, and its common transposition within frames
normalizes the internal product and commutes with the block
permutations. This preserves the hierarchy, including all six
five-sets. It need not preserve the successive subgroups after
separating the individual internal factors. Removing just one
of the two exchanged factors breaks that symmetry.

For a lift fixing **every** stage, transport the two names by
the same displacement, using the first name to compute it as follows.
\[
                (x,y)\longmapsto (j x,y+x+j x).
\]
The difference is now fixed. This agrees with the componentwise
map on all 64 names with difference zero or \(p\), hence also
on the original 32. It commutes with all translations in the
difference variable, which determines this lift uniquely from
its values on the diagonal. Within frames it acts by the common
transposition and fixes every frame label. This proves the
stagewise statement, also on deleting the all-zero pair. The
choice of the first coordinate matters outside the 64-name set.

## Why the height is forced

For \(m=2^h\) leaves each rank and each incidence with one of
its \(h\) ancestors would give \(N=(h+1)m\) internal frames.
The number of further factors in a maximal chain in dimension
\(4N\) is \(v_5(N!)\). The number of internal nodes available for
file readings is \(m-1\). Equality holds for **exactly \(h=3\)**
among positive heights. At heights one and two the valuations
are zero and two, one short each time. At three,
\[
                     v_5(32!)=6+1=7=8-1 .
\]
At every height at least four, \(N\ge5m\), so the first floor
alone is at least \(m\). This is independent of the geometric
constraint that the prefix count agrees with ordinary line rank
only at heights two and three for \(h\ge2\), proved in the
linked prefix note. Thus the extra affine condition separates
the two small geometric possibilities.

There is a second way to single out three. For a square cross
matrix of side \(s\) with diagonal doubling as in the
[disjoint triangle calculation](chan-pak-disjoint-triangle-cost.md),
the \(2s-1\) diagonals give that many cyclic factors of total
binary length \(s^2\). The free binary space on the first
character layer has dimension \(2^{2s-1}\). The equation
\(c(2^{2s-1})=s^2\) holds only at \(s=3\). At one and two
the left sides are zero and two. At four the first floor
alone is 32, already greater than 16, and it quadruples with
each increment of \(s\), faster than the square thereafter.
This is a statement about the carry rule. It does not posit a
corresponding Walsh theorem at larger tournament orders.

## A symmetry obstruction on the 39 paths

Under the [39-path assignment](chan-pak-thirty-nine-dyadic-packing.md),
a sign label \(j=2^v(2k+1)\) names the \(k\)-th interval of
width \(2^v\). The base orbit indexes its rank or file reading.
For an extra orbit with coefficients \(u',b'\) in the sign note,
the diagonal is at leaf \(2^v k+u'2^{v-1}+b'-1\) of that interval.
This identifies the layers as follows.

| Factors | Paths | Fixed under componentwise reversal | Transpositions |
|---|---:|---:|---:|
| Rank and diagonal | 32 | 2 | 15 |
| Nonroot file | 6 | 0 | 3 |
| Root file | 1 | 1 | 0 |

Indeed the first row comprises single E triangles and all double
choices, the second single pentagons and the single C choices,
the third the empty choice. Reversal respects these three sets.
A permutation square root cannot preserve them individually
since two of the transposition counts are odd. The four-path
crossing in the path note achieves the minimum for this partition
too, by pairing a single E triangle transposition with the
single C transposition. Thus indexing all 39 sections by paths
does not identify their two quarter-turn actions. A simple section
is not being used as a group action on a single path.

## Reproduction

The [checker](../04-computation/experiments/walsh_paired_completions_and_thirty_nine_frames.py)
tests both lifts on all pairs, all six five-sets, the group order
bounds, the binary rank of the actual readings and the induced
partition of all 39 paths.

    python3 -B 04-computation/experiments/walsh_paired_completions_and_thirty_nine_frames.py
    python3 -OB 04-computation/experiments/walsh_paired_completions_and_thirty_nine_frames.py
