# Tournament matrices as an exact language of count-cycles

The point is to build vertices out of actual path words rather than
drawing \(C_m\) after being told \(m\). There is also a sharp
asymmetry in what happens if the matrix is allowed one illegal pair.

## 1. The matrix domain and the cycle decoder

Take Boolean square matrices \(A\) with
\[
A_{ii}=0,\qquad A_{ij}+A_{ji}=1\quad(i\ne j)
\]
where addition is integer addition. This is an exact Boolean cube:
one independent bit per unordered off-diagonal pair. Allowing
a missing pair or a bidirected pair is a genuine relaxation.

A path word \(v_1\cdots v_n\) can be specified without the word
by its edge-incidence matrix \(B\). The exact \(B\)-language is
\[
0\le B\le A,\quad B\text{ Boolean},\quad
\text{row and column sums}\le1,\quad \sum B_{ij}=n-1,\quad B^n=0.
\]
Why the last constraint matters: row and column constraints
allow disjoint directed paths **and cycles**. Nilpotence excludes the
cycles. With \(n-1\) arcs remaining there is exactly one component,
including any isolated vertices in that count. Thus the admissible
\(B\)'s are exactly the Hamiltonian paths; each has a unique word.
For \(n=1\) use the zero matrix and the one word. This differs from
taking an ordinary matrix power of \(A\), which counts walks and
allows repeated vertices.

Now use those admissible permutation words as vertices of a
directed graph. The successor is the next **admitted** word in
cyclic lexicographic order, wrapping at the end. This rule can
be computed from A without already giving a target length:
for each prefix record the used set S and the last vertex v.
Count completions from \((S,v)\) by summing over unused \(w\)
with \(A_{vw}=1\), adding it to S. At a full set the count is 1.
These counts give lexicographic rank and unrank by summing
or skipping prefix blocks; the successor moves to the next
rank and wraps. Thus it stitches the accepted words into exactly
one cycle of length \(H(A)\), a loop at \(H=1\). For tournaments,
Rédei's theorem makes the cycle odd. Disjointly union these
graphs over all labelled tournament matrices (or over one chosen
labeling of each class) to get a single abstract graph whose directed
cycle lengths are exactly the tournament Hamiltonian-path spectrum.

The order in the decoder is a choice, not an invariant geometric
adjacency among Hamiltonian paths. A graph with only single-bit
toggles would be bipartite and could not have an odd directed
cycle at all. What is intrinsic is which words are admitted and
the resulting cycle length. The known gap problem is precisely
which lengths are in the image, not whether the decoder can be built.
For the underlying conjecture see
[Chan–Pak, Conjecture 6.2](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf).

If the strong components of \(A\) are ordered \(A_1\to\cdots\to A_k\),
then the accepted path word is an ordered concatenation of its
words from the components. Use lexicographic order within each
component and order the tuples by mixed radix. Under this decoder
the full cycle is a carry-counter built out of the component
cycles, of period \(\prod_i H(A_i)\), not an arbitrary sum of
periods. This explicitly realizes the multiplicative reduction.

## 2. Why the skew-complementary matrix domain excludes 7 and 21

Every tournament admits a path by one-vertex insertion, so one
can relabel any candidate to have all superdiagonal entries 1.
Testing the other \((n-1)(n-2)/2\) pair bits is complete at each
order. The accompanying replay tests the complete strong
spectra at orders 3 through 6, recovering the following:

| Strong order | Exact path counts |
|---|---|
| 3 | 3 |
| 4 | 5 |
| 5 | 9, 11, 13, 15 |
| 6 | 15, 17, 19, 23, 25, 27, 29, 31, 33, 37, 41, 43, 45 |

No order-two strong tournament exists. The
[Busch strong-tournament lower bound](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v13i1n3)
gives at least 25 at every order ≥7 (the
[prior independent audit](../exclusion_7_21_20261103/PROOF.md)
instead uses an elementary strong-deletion lemma and the complete
seven-vertex head). Thus no strong component has count 7 or 21.
For a product to be 7 or 21, some factor must be divisible by 7,
and since the product is at most 21 and each factor divides it,
the factor has to be 7 or 21. This rules out the two necklaces
in the full matrix domain.

A sharper principal-submatrix formulation: **\(H\le7\) is
equivalent to avoiding the six strong order-five tournament types
and the ordered join of two directed triangles as principal
submatrices, modulo relabeling.** If there is a strong component
of order ≥5 it contains a strong five-vertex principal submatrix
by the strong-deletion result. Otherwise if there are two
nontrivial components, choose a triangle from each. Conversely
either witness forces at least 9 paths by monotonicity under
insertion. If neither occurs, the only nontrivial component,
if any, has at most four vertices and contributes 3 or 5.
The width six is sharp: two ordered triangles have 9 paths,
but all proper principal submatrices have at most 3.
For \(H\le21\) the inherited basis has 56 matrices and sharp
width nine, witnessed by the ordered join of three directed
triangles (27 paths, all proper principal submatrices ≤9).
These are exact hereditary thickness tests for the two thresholds,
not finite forbidden sets for the full spectrum.

## 3. Sharp repair of the forbidden lengths in nearby matrix domains

Let the entries missing a complement on one pair be 00 (blank) or
11 (doubled). For an ordinary tournament with this pair unset,
write \(c\) for paths using neither directed edge, \(a,b\) for
those using the two directions respectively. No Hamiltonian word
can use both directions. Then the two ordinary completions
have \(c+a,c+b\); the blank and doubled reads have \(c,c+a+b\).
In particular the blank read is the **intersection** of the two
path languages and the doubled read is their **union**.

Outgoing row masks below have bit j for an arc to vertex j:
* **7 by one blank pair**, minimum order five: erase pair \(\{0,2\}\)
  to obtain \((10,28,24,16,1)\). Both ordinary completions have 9,
  and their path-set intersection has 7.
* **21 by one blank pair**, minimum order six: the rows
  \((14,28,56,48,33,1)\) have pair \(\{1,5\}\) blank.
  Its ordinary completions have 23 and 41, with intersection 21.
* **21 by one doubled pair**, minimum order six: the rows
  \((30,60,56,49,32,1)\) have pair \(\{0,3\}\) doubled.
  Its ordinary completions have 17 and 19; they have 15 paths in
  common and their union has 21.
* **7 cannot be made by a single doubled pair at any order**,
  but can be made by two: the order-four matrix with rows
  \((14,12,9,1)\) is the transitive four-board plus the reverse
  directions on \(\{0,2\}\) and \(\{0,3\}\).

The two blank minima follow because blanking never adds paths,
and the replay checks ordinary maxima 5,15 at orders four and five.
For the double-21 minimum, the finite controls test all frames
through five. These also cover every realizable doubled board:
label by its admitted Hamiltonian word, then choose a tournament
completion preserving the spine.

Here is the all-order part of the double-7 obstruction. Strong
components of a tournament with one doubled pair still form a
linear dominance word, because all intercomponent pairs have one
arc (the double lies inside a component). If the count is 7 then
all components except the one containing the double must have
count 1: they are ordinary tournament components, cannot supply 7,
and their total product divides 7. Thus consider the strong
component containing the double alone. At order two it has count
two, not 7. At order ≥3 at least one ordinary orientation of
its doubled pair is strong. To see this, delete one direction.
If the result is not strong, its strong components occur in a
dominance order and the deleted direction has to run from the last
to the first, since adding it makes the whole component strong.
The other direction goes from first to last. There is an alternate
first-to-last path avoiding that direct edge: use a middle
component, or, if there are only two components, the extra vertex
inside a nonsingleton end component (the appropriate endpoint has
an in- or out-neighbor there by strongness). Reversing the direct
edge therefore still leaves the whole digraph strong. This proves
the claim. At order ≥5 the strong completion has at least 9 by
the lower bound, and the doubled language contains it. At orders
3 and 4 the complete framed controls exclude 7. This argument
shows exactly where adding permission and deleting permission differ.

## 4. An alternative vertex set and its warning

The [odd-cycle collection formula](../../06-writeups/research-document-for-mathematicians.md)
also realizes the count as \(I(\Omega(T),2)\), where \(\Omega(T)\)
has a vertex for every directed odd cycle in \(T\) and connects
intersecting cycles. Replace each vertex by a two-clique of marked
copies with all inherited conflict edges: the independent sets of
the expanded graph are then exactly the marked collections counted
by \(I(\Omega(T),2)\). These can also be placed around a deterministic
count-cycle. Do not omit the representability constraint on \(\Omega\):
arbitrary conflict graphs already admit 7 (take \(K_3\)) and 21
(take \(K_{10}\)) at the same evaluation. The input tournament is
the real restriction, not the choice to draw a circle from its
counted objects.

Replay: node replay.cjs compares enumerated path words with the
rank/unrank count-cycle for the relaxed examples, and checks the
complete finite head and minima used in the proof.
