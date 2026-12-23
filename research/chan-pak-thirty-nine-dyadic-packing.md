# Thirty-nine Hamiltonian paths in the dyadic sign fibers

**PROVED with finite-exact input.** There is an eight-vertex tournament
and a reversible assignment of its Hamiltonian paths to the 39
[dyadic sign-orbits](../05-knowledge/results/binary_39_alternating_63_golden_triples_20261206/README.md).
The 15 base readings correspond exactly to empty or single-cycle
packings and the 24 extra readings exactly to double packings.
The fibers embed in the graph side of the normalized Walsh torsion.
A square root of the componentwise reversal permutation exists on
the 39 paths. Any such root moves at least four paths across valuation
levels, and four suffice for the chart below.

## An ordinary tournament, and the two-color convention

Take seed E of the [intersecting triangle classification](chan-pak-intersecting-triangle-cores.md).
Its outgoing masks on \(0,\ldots,4\) are \(12,21,24,18,1\),
bit \(i\) denoting a win over \(i\). Its least mask is 41, the
[strong type reached at flip distance two](square-sum-fifteen-eight-nine-torsion.md)
from the one-back-edge nine-path type. Append a directed triangle C
on three new vertices, with all comparisons from E to C. Every full
path is uniquely a path of E followed by one of C. Cycles lie in
the components, with at most one disjoint cycle per component.
There are four triangles and two pentagons in E. Thus
\[
  I(t)=(1+6t)(1+t)=1+7t+6t^2,\qquad H=I(2)=1+14+24=39 .
\]
The [packing defect](chan-pak-disjoint-triangle-cost.md) is 18.
For comparison the apex with word \(101000\) has 39 paths and
defect zero. These examples distinguish the path count from the
statistic needed to make this split.

For an actual bijection, write a cycle as a cyclic word and give
it one of two colors. The empty choice in E is path \(10234\).
Use the following table, where every indicated cycle occurs as
a consecutive segment up to cyclic rotation.

| E cycle | Color zero | Color one |
|---|---|---|
| 024 | 14023 | 31240 |
| 123 | 02314 | 40231 |
| 031 | 03124 | 31024 |
| 034 | 12403 | 12340 |
| 02314 | 23140 | 31402 |
| 03124 | 24031 | 40312 |

These are 13 distinct valid paths including the empty choice, and
exhaust the count. In local triangle names \(0\to1\to2\to0\)
use \(201\) for empty, \(012,120\) for colors zero and one.
Concatenate to obtain the promised ordinary paths. The table
is a choice. The pairs of rows have intrinsic meanings. The
unique anti-automorphism of E is \(\rho=(0\,3)(1\,4)\), as
checking 120 permutations shows. The successive pairs are the
triangles through its fixed point 2, the triangles avoiding 2,
and the spanning cycles.

## The sign groups inside the Walsh group

Use \(A,\tau,e_S,J\) from the
[tree-completion construction](walsh-five-tree-completions-and-the-ninth-step.md).
The star generator \(e_S\) has order eight. The independent
element \(\tau=2e_a\) has order two. This follows immediately
from their rows in \(8M^{-1}\) since \(4e_S\ne\tau\).
Both are fixed by \(J\). For each label \(1\le j\le15\), let
\(v=v_2(j)\) and put
\[
 K_j=\langle\tau,2^{3-v}e_S\rangle
   \simeq C_2\times C_{2^v}.
\]
On \((\mathbf Z/16)^2\) the kernel of \(\operatorname{diag}(2,j)\)
consists of \((8u,2^{4-v}b)\). Map this pair to
\(u\tau+2^{3-v}b e_S\). This is an isomorphism onto \(K_j\).

Take the nonzero elements up to inversion, retaining the name \(j\).
The base orbit is \(\tau\). The other representatives are uniquely
\[
          u\tau+2^{3-v} b e_S,\qquad
          1\le b\le2^{v-1},\quad u=0,1
\]
when \(v>0\). Thus the counts are \(1,3,5,9\) by level. Distinct
labels can have exactly the same subgroup, so forgetting labels
destroys the count. Replacing the diagonal by the alternating block
with off-diagonal entries \(j,-j\) would give the old total 63.
The fiber at 8 would then require a subgroup \(C_8^2\), impossible
in \(A\) since \(|4A|=2\).

## Where the 15 and 24 go

Use this order in each level, inherited from the unique
[square-sum path](square-sum-fifteen-eight-nine-torsion.md)
directed from 8 to 9. The last column counts extra orbits per label.

| \(v\) | Labels in path order | One base choice per label | Extra |
|---:|---|---|---:|
|0|1, 15, 3, 13, 5, 11, 7, 9|one colored E triangle|0|
|1|10, 6, 14, 2|one colored E pentagon|2|
|2|12, 4|one colored C triangle|4|
|3|8|empty packing|8|

For the base choices take rows in table order and color zero first.
This gives the 15 base orbits. For a double packing choose \(v=1,2,3\)
by which pair of rows contains the E cycle. Read three bits in order,
the index in that pair, the E color and the C color. Use the first
\(3-v\) bits to index the label within that level from zero. Read the
last \(v\) bits as the unsigned integer \(2(b-1)+u\), most significant
bit first. This specifies exactly one extra orbit, and division with
remainder recovers all three bits. Thus every positive level receives
eight double packings. The result is
\[
             8(1)+4(3)+2(5)+1(9)=15+3\cdot8=39 .
\]
The [line basis](eight-binary-tilings-and-chess-lattices.md)
then identifies each base choice with a rank or file aggregate and
each double choice with one marked diagonal. The square-sum endpoints
have different jobs. Label 8 has the empty choice and all eight
pentagon doubles, while 9 has only one single triangle. The order
on names and the cycle table are retained data.

## The sharp cost of taking a quarter turn

On each component reverse the path word and apply the corresponding
anti-automorphism to its letters, using \(i\mapsto-i\bmod3\) on C.
Rejoin in the original component order. Call this permutation \(B\).
It is componentwise reversal, not an anti-automorphism of the joined
tournament. On E the fixed paths are \(10234,31240,40231\).
On C only \(201\) is fixed. Reading the table gives

| Level | Paths | Fixed | Transpositions |
|---:|---:|---:|---:|
|0|8|2|3|
|1|12|0|6|
|2|10|0|5|
|3|9|1|4|

In particular \(B\) respects each level and all three pairs of E
cycle types. Finer symmetry fails. For the two fixed E paths other
than \(10234\), the assigned triangles are exchanged by converse.
In fact no table using two colors per cycle, the same empty path and
consecutive segments can respect the underlying cycle for more than
ten of the twelve entries. Each pentagon is self-converse under
\(\rho\) and has just one fixed cut. To respect cycles everywhere,
the two paths for each pentagon would have to be exchanged, since
two fixed cuts are impossible. That would leave the two fixed paths
to triangles, none of which is fixed. A single failure is also
impossible. The multiset of cycles after applying reversal to paths
and the multiset after applying it to cycles agree, so disagreements
cannot number one. The table attains ten.

For \(Q^2=B\), each pair of transpositions of \(B\) supports a
four-cycle of \(Q\), and every transposition must be paired in
this fashion. Two levels have odd transposition counts. Thus some
four-cycle must alternate between levels, moving four paths.
Pair one level-zero transposition with one level-two transposition
and pair the rest internally. For pairs \((a\,b),(c\,d)\) take
\((a\,c\,b\,d)\). Fix the three remaining points. This gives nine
four-cycles, with exactly four paths changing levels. Each four-cycle
can be labeled by \(1,2,4,3\) in the critical group of the
square-sum graph, so the turn is multiplication by two there,
a square root of negation modulo five. The labeling is extra data.
This permutation cannot be a restriction of the graph turn \(J\)
acting on individual elements, since \(J\) fixes every \(K_j\)
pointwise.

More generally appending \(k\) ordered triangle components to E
gives \(13\cdot3^k\) paths and exactly three fixed by the corresponding
componentwise involution. A permutation square root exists precisely
when \(13\cdot3^k-3\) is a multiple of four, or \(k\) is odd.
This tests an infinite family of realizations. It leaves the
universal Chan–Pak spectrum question **OPEN**.

## Reproduction

The [checker](../04-computation/experiments/chan_pak_thirty_nine_dyadic_packing.py)
uses all permutations through eight names, all sign kernels modulo
16 and the actual Walsh generators. It tests the path and cycle
assignments, fixed points, crossing bound and an explicit square root.

    python3 -B 04-computation/experiments/chan_pak_thirty_nine_dyadic_packing.py
    python3 -OB 04-computation/experiments/chan_pak_thirty_nine_dyadic_packing.py
