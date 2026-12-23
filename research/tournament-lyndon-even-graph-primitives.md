# A connected Walsh pairing of Lyndon tournaments with even graphs

**PROVED.** For every odd prime \(p\) there is a reversible map
from ordinary tournament types to ordinary even graph types in
all sizes, including the empty objects. It takes the Lyndon
factors of the ordered strong components to the connected
components of the graph, preserving their individual sizes
and multiplicities. Every factor is paired to a graph on which
its primitive signed sum is **nonzero modulo \(p\)**. One may
use \(p=5\) throughout. In every odd size greater than one the
path graph is necessarily paired with one strong tournament whose
number of Hamiltonian cycles is prime to \(p\).

The construction is intrinsic to isomorphism types once the
conventions below are fixed. It still uses whole finite matrices
and an order to resolve choices. It makes no assertion of a
unique or local correspondence. At the labeled level there is a
[sharp obstruction and a solvable group result](tournament-solvable-odd-stabilizer-correspondence.md).
At the marked level the [affine algorithm](tournament-affine-odd-hall-mean-correspondence.md)
preserves the even part on each orbit of the odd Hall subgroup.

## What changes from the earlier type bijection

The [earlier construction](../05-knowledge/results/tournament_even_bijection_20261011c.md)
used the equality of counts of
[Royle, Praeger, Glasby, Freedman and Devillers](https://arxiv.org/pdf/2204.01947)
and matched the irreducible lists by rank. Here the matrix itself
proves equality and imposes a nonvanishing condition. The input
is the signed Walsh basis of [THM-4721, Theorem W](../01-canon/theorems/THM-4721-twisted-burnside-on-odd-fixed-point-sets-sylow-refinement-of-even-graphs-and-tournaments-components-walsh-basis.md).
For context, [Lyndon tournament densities](https://arxiv.org/pdf/2310.19482)
also use this alphabet of strong components. The construction
below works integrally on finite boards. The crucial operation is
a signed sum with a specified first block.

## Two bases and two factorizations

On a tournament \(T\) put \(x_{ij}=+1\) for \(i\to j\) and
\(-1\) otherwise. Orient each graph model \(G\) arbitrarily.
Call it even if every automorphism reverses an even number of
these directions. For even \(G\) let \(W_G(T)\) be the sum over
all distinct labeled copies of \(G\) on the vertices of \(T\)
of the product of \(x_{ij}\) over the transported arrows.
Each copy has a well-defined sign. Choosing new model directions
can only negate the whole column.

On the full labeled cube the Walsh matrix has inverse its
transpose divided by \(2^{\binom n2}\). Invariant functions
over \(\mathbf Z[1/2]\) therefore have two bases. One consists
of the indicators of tournament orbits. In the other, signed
monomials are permuted up to sign. A negative stabilizer forces
the coefficient to vanish, and on every other orbit one
coefficient specifies all the others. These are exactly the
\(W_G\). Hence the full integer matrix
\(M_n=(W_G(T))_{T,G}\) is square with determinant a signed power
of two. No prior enumeration is needed.

An even graph is a multiset of connected even graphs. Indeed
internal automorphisms extend, and permutations of identical
components preserve orientations when all copies use the same
model. A tournament is a word in its strong components, with
every intercomponent arrow pointing forward. Write the product
of words as an ordinal sum. Order strong types by size and
then least mask. Give each letter weight its number of vertices.

A Lyndon word is strictly smaller than every proper nonempty
suffix, in lexicographic order. The [factorization lemma](../05-knowledge/results/tournament_even_bijection_20261011c.md)
gives a unique nonincreasing sequence of Lyndon factors.
In brief, if \(u,v\) are Lyndon and \(u<v\), then \(uv\)
is Lyndon and \(uv<v\), by comparing suffixes. Split off
the least nonempty suffix and recurse. The preceding last
factor cannot be smaller, by the concatenation property, and
in any nonincreasing factorization this last suffix is forced.
Thus tournaments too correspond to multisets. Induct on weight
using the square matrix \(M_n\). Multisets with at least two
members already have equal counts by smaller weights. Hence
the Lyndon words of weight \(n\) and connected even graphs
of size \(n\) have equal counts as well.

## Integral cancellation of disconnected columns

Take formal integer combinations of tournaments. For a board
\(T\) define
\[
 \Delta T=\sum_{A\subseteq V(T)}T[A]\otimes T[V(T)\setminus A].
\]
The empty tournament is the unit \(1\). This operation respects
ordinal multiplication, since choosing a subset amounts to
choosing one in each factor. Call \(z\) primitive when
\(\Delta z=z\otimes1+1\otimes z\).

For a strong letter \(T\), fix a root in its least mask, say
vertex zero. Take the following sum over ordered partitions
into nonempty blocks, with the root in the first block.
\[
 P_T=\sum_{(A_1,\ldots,A_r)}(-1)^{r-1}
                     T[A_1]\cdots T[A_r].
\]
This is primitive. Fix a nontrivial split into two named sides,
putting the root on the left by symmetry. Fix the ordered
partitions on each side resulting from intersection and deletion
of empty blocks. In every interleaving the first block starts
with the left side. Find the first right block. If it shares
a position with a left block, split that position into left
then right. Otherwise merge it into the preceding left block.
These are inverse operations preserving both restrictions and
reversing the sign. This argument also explains the root condition.

For a longer Lyndon word \(w\), take its longest proper Lyndon
suffix \(v\), write \(w=uv\) and use
\[
                 P_w=P_u P_v-P_v P_u .
\]
Here \(u\) is Lyndon and \(u<v\). Indeed the last Lyndon
factor of \(u\) is smaller than \(v\), for otherwise the
factorization of \(u\) followed by \(v\) contradicts the
factorization of \(w\). If \(u\) had multiple factors,
its last factor concatenated with \(v\) would give a longer
proper Lyndon suffix. The commutator is primitive by multiplying
out its two coproducts.

Replace each tournament row with the product of the \(P_w\)
for its nonincreasing Lyndon factors, in that order. This row
change is integral with determinant one. In increasing number
of strong letters, then lexicographic order, its leading word
is the original with coefficient one. Refining a single letter
strictly increases the number of letters. With that number
unchanged the bracket comparison uses \(uv<vu\), and all
substitutions of equal letter length preserve the first
strict difference.

For a graph with \(s\) connected components the evaluation
\(W_G\) on a product of \(r\) primitive elements vanishes if
\(s>r\). In fact, temporarily order the components and sum over
all ordered splittings of the vertices into their respective
sizes, evaluating each component on its own part. Divide by
the factorial of each repeated component multiplicity to undo
the ordering, using consistent model orientations. This evaluation
uses the iterated coproduct. Each primitive must go wholly into
one tensor position, so every nonempty position needs a factor.
The signs are independent across components.

## The connected matrix and the map

Write
\[
                   B_n(w,G)=W_G(P_w)
\]
for the connected square block. The preceding row change makes
\(M_n\) block triangular by number of factors and components,
with \(B_n\) as its one-factor diagonal block. All diagonal
blocks are square integer matrices, by the multiset counts
at each fixed length. Their determinants multiply up to sign to
a power of two. In particular
\[
                         |\det B_n|=2^{b_n}.
\]
This proves the stronger pairing claim. Work modulo \(p\),
take the first remaining column, and choose the first row for
which both the entry and its complementary minor are nonzero.
Such a row exists by determinant expansion. Pair them, remove
that row and column, and repeat. Proceed independently for each
weight. Replace the Lyndon factors by their matched connected
graphs and take disjoint union. For the inverse, replace components
by inverse partners, sort them nonincreasingly and concatenate.
The output is independent of all input vertex names.

For reproducibility, number unordered pairs lexicographically
starting at the low bit. A one denotes that the lesser vertex
wins, or an edge is present. Minimize the integer over all
namings. Use lexicographic order on words and least mask on
graph types, bringing the path graph to the front when \(n\)
is odd. The single-vertex graph pairs with the singleton. In
particular transitive boards map to empty graphs. A prime choice
or changes to the tie order can change the bijection.

There is also a check on the determinant. With \(t_0=1\) and
\(t_n\) the full type counts, put \(d_n=\log_2|\det M_n|\).
Then
\[
             d_n=\sum_{i=1}^n b_i
                            \sum_{r=1}^{\lfloor n/i\rfloor}t_{n-ri}.
\]
For equal factor and component counts every tensor position
receives exactly one factor. With consistent column signs the
matrix on those rows is the substitution on commutative monomials
induced by the maps \(B_i\). Indeed expanding a product counts
exactly the assignments with identical output letters unnumbered.
Over the complex numbers triangularize each \(B_i\). A fixed
letter of weight \(i\) occurs at least \(r\) times in exactly
\(t_{n-ri}\) monomials. Multiplying the diagonal entries proves
the formula. The integer block proof requires no choice of
eigenvectors.

## What survives over the integers and on finite-field K-groups

**PROVED.** In fact
\[
                  B_n=2^{n-1} C_n,\qquad C_n\text{ integral}.
\]
This explains the common factor in the path column. To see
it, retain the actual vertex sets in the primitive construction.
For products use disjoint sets, with the same names in both
orders of a commutator. The signed cancellation above holds
for each specified split into two nonempty subsets separately,
even before forgetting names. For the commutator, splitting
a factor internally gives zero by induction. The two terms
with the complete factors on opposite sides cancel as well.

Fix one labeled copy of the oriented graph and expand each
factor as \(1-2[\text{the arc disagrees}]\). For a selected
edge subset \(F\) that is disconnected on the full vertex set,
the disagreement product uses only the two induced boards of
some nontrivial split. Hence it evaluates to zero on a primitive.
Every survivor pays at least \(n-1\) factors of two. Sum over
copies only after this cancellation. In particular \(C_n\bmod2\)
is obtained by summing just spanning trees. Reversing one
orientation in such a tree changes its disagreement product
modulo two by a product on a disconnected forest, so the
orientation convention disappears in this reduction.

At five the unscaled Walsh determinant has exponent \(49\).
The smaller factors account for eight. The connected matrix
has size eight, so stripping off \(2^4\) per row costs 32,
leaving \(49-8-32=9\). In fact the Smith entries of \(C_5\)
are
\[
                     1,1,1,2,2,4,4,8 .
\]
The checker verifies this with exact elimination at two. At a
pivot of minimum valuation \(v\), replace the remaining matrix
by its Schur complement times the odd part of the pivot.
This is an integral operation over the localization at two
and preserves the remaining valuations. The determinant theorem
excludes other primes. This gives another occurrence of eight
and nine, with a different meaning from the affine chain lengths.

For every \(d\ge1\), both \(B_n\) and \(C_n\) are invertible
as transformations on copies of \(K_{2d-1}(\mathbf F_2)\).
Indeed [the finite-field formula used here](quillen-five-frames-and-binary-matrix-ranks.md)
gives an odd cyclic group of order \(2^d-1\). A power of two
acts invertibly. At \(d=32\) this includes the entire returning
five. The mod-five matching records nonzero individual entries
on its five-primary component, while the full linear map acts
on every component. Invertibility alone does not give a single
permutation supported on units at all primes. Through size six
the checker independently finds such a matching using entries
that are themselves signed powers of two. Whether that stronger
requirement works at all orders is open here. The calculation
uses Quillen's finite-field result alone. It needs no generalized
Lichtenbaum–Quillen formula for a number field. For a related
distinction between equality of characters and an integral
index see the [permutation lattice comparison](lichtenbaum-artin-halving-permutation-lattice-and-two-sum-menus.md).

## The Hamiltonian column

For \(n\ge3\) odd, orient the path graph \(Q_n\) along the path.
Its reversal flips an even number of edges. Let \(C(T)\) count
directed Hamiltonian cycles modulo rotation. Then
\[
 B_n(w,Q_n)=
 \begin{cases}
  2^{n-1} C(T)& w\text{ consists of the single letter }T,\\
  0& w\text{ has two or more letters}.
 \end{cases}
\]
Reversing the chosen sign of the column negates the formula.
This is the reason that the path graph has to receive a strong
type with \(p\nmid C(T)\). At five the regular tournament has
two such cycles but is not forced to be the partner.

To prove it, extend the Hamiltonian path count \(H\) linearly.
It is multiplicative on ordinal sums, including \(H(1)=1\).
Expand
\[
 H(T)=2^{1-n}\sum_{\sigma}\prod_{j=1}^{n-1}
             (1+x_{\sigma(j),\sigma(j+1)}).
\]
The only connected terms are spanning paths. Each contributes
twice for its two directions, so on primitives in odd degree
\(H=2^{2-n}W_{Q_n}\). The disconnected part is a linear
combination of disconnected even columns by invariance, hence
vanishes there. All commutators vanish under \(H\).

For one strong letter use the
[odd-cycle formula](https://arxiv.org/pdf/2307.05569) on every
induced board. A path count is a sum over partitions into
singleton vertices of weight one and directed odd cycles of
weight two. In the signed sum defining \(P_T\), fix one such
partition with \(k\) objects. It contributes its weight times
\(\sum_{r=1}^k(-1)^{r-1}(r-1)!{k\brace r}\), where the braces
count set partitions. The object containing the root must be
in the first group. This sum is one for \(k=1\) and zero
otherwise, by taking the exponential generating series
\(\log(1+(e^z-1))=z\). Only a spanning odd cycle survives,
giving \(H(P_T)=2C(T)\).

For an independent derivation of the odd-cycle formula, use
commuting variables satisfying \(z_i^2=0\), diagonal \(Z\)
with these entries and tournament adjacency matrix \(A\).
Writing \(z_S=\prod_{i\in S}z_i\), the finite walk series gives
\[
 \sum_S H(T[S])z_S
   =1+\mathbf 1^\top (I-ZA)^{-1}Z\mathbf 1
   =\frac{\det(I+Z(I+A^\top))}{\det(I-ZA)} .
\]
The second equality uses the rank-one determinant identity and
\(A+A^\top=\mathbf1\mathbf1^\top-I\). Take the logarithm
over the rationals and use the trace expansion. Repeated vertices
vanish. Length one contributes \(\sum_i z_i\). A directed
cycle of length \(k\ge2\) contributes \(1+(-1)^{k-1}\) times
its monomial, because the transpose reverses traversal and the
\(k\) choices of starting vertex cancel the denominator \(k\).
Exponentiation yields the stated packing sum.

Consequently the correspondence also gives a precise multiplicative
restatement of [Chan–Pak, Conjecture 6.2](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17).
Give a connected even graph the weight \(H\) of its inverse word.
The weight of any multiset is the product. Every prime Hamiltonian
target needs just one nontrivial strong letter after singleton
components are removed. More generally the full conjecture is
equivalent to attaining all odd primes other than 7 and the
additional numbers \(49,343,63,7p\) for primes \(p\ge5\)
other than 7, together with the [known exclusions](../01-canon/theorems/THM-1370-h-spectrum-omits-7-21-all-n.md).
Indeed write an odd target \(7^a m\) with \(7\nmid m\).
For \(a\ge2\), every such exponent is generated by 2 and 3.
For \(a=1\) use a prime factor of \(m\) at least five or use
\(9\mid m\), except at the two holes. This reduction supplies
no universal prime construction. The path column controls
cycles, whereas the target counts all paths. See also the
[quantitative obstruction near the minimum ternary companion](chan-pak-intersecting-triangle-cores.md).

## Exact checks

**FINITE-EXACT.** The [checker](../04-computation/experiments/tournament_lyndon_even_graph_primitives.py)
uses all labeled orientations and graph supports through size
six, all renamings, rooted ordered partitions, fraction-free
determinants, matching at 3 and 5 and inversion at 5. It
checks the path identity by direct walks and every disconnected
column against every primitive. At five, for example, the
lexicographic convention above pairs the path with tournament
mask 12, where \(C=1\), and the word singleton, singleton,
directed triangle with the four-leaf star.

| Size | All types | Connected | \(d_n\) | \(b_n\) |
|---:|---:|---:|---:|---:|
|1|1|1|0|0|
|2|1|0|0|0|
|3|2|1|2|2|
|4|4|2|8|6|
|5|12|8|49|41|
|6|56|43|378|325|

    python3 -B 04-computation/experiments/tournament_lyndon_even_graph_primitives.py
    python3 -OB 04-computation/experiments/tournament_lyndon_even_graph_primitives.py
