# Which row and column identifications remember a tournament?

**PROVED.** Two zero-diagonal tournament matrices equivalent by
independent row and column permutations are isomorphic by one
simultaneous permutation whenever the order is at most eleven.
Twelve is sharp. At order five the implication also holds with
all permutations required to preserve a given affine marking.

There is a stronger test at five. Hold the rows fixed and ask how
many column orders give tournaments. The answer is **one on the
42 rigid lifts and two on the ten symmetric lifts**. Here the
column test permits all permutations and rigidity concerns the
ordinary tournament. The unique alternative on a symmetric board
generates exactly the cyclic group needed to separate the repeated
Hamiltonian objects. Thus the extra coordinate of the
[Hamiltonian pair construction](tournament-five-canonical-hamiltonian-pairs.md)
can be obtained from the binary matrix itself.

The question comes from comparing §§5.3 and 11 of the manuscript
discussed below with the
[matching between row and column labels](tournament-overlap-diagonals-matching-holonomy-matrix-actions.md).
The proof is independent of the manuscript's algorithmic claims.

## The relative permutation

Let \(A_{ij}=1\) mean that \(i\) beats \(j\). After a simultaneous
renaming we need only consider
\[
                   B_{ij}=A_{i,\pi j}.
\]
Suppose both \(A,B\) are tournaments. On a moved cycle of \(\pi\)
use coordinates in \(\mathbb Z/k\) in which \(\pi\) adds one.
The zero diagonal of \(B\) forces \(A_{i,\pi i}=0\). Length two
is impossible. The comparisons of \(B\) force
\(A_{i,\pi^2 i}=1\) and for \(3\le t\le k\)
\[
 A_{i,\pi^t i}=1-A_{\pi^{t-1}i,\pi i}
              =A_{\pi i,\pi^{t-1}i}.
\]
Thus for \(1\le t\le k\) the entry equals one exactly at even
\(t\). Taking \(t=k\) makes \(k\) odd. Within a cycle \(B\)
reverses every comparison of \(A\).

Between different cycles of lengths \(k,l\), we have
\(A_{i,\pi j}=A_{\pi i,j}\) by the two tournament identities.
The entry on coordinates \(x,y\) is therefore
\[
       A(x,y)=w(x+y),\qquad B(x,y)=w(x+y+1),
       \quad w:\mathbb Z/\gcd(k,l)\longrightarrow\{0,1\}.
\]
Indeed \((1,-1)\) generates the kernel of the sum modulo the
gcd, by its order. Use one word per unordered pair of cycles
in a chosen order, complementing in the opposite order.
These conditions are sufficient too, by direct substitution.

### Reflecting the cycles

Map each cycle \(i\) by \(x\mapsto p_i-x\). This takes \(A\)
to \(B\) within each cycle. Across two cycles it suffices that
\[
     w(t)=w(c-t)\quad\text{for all }t,\qquad p_i+p_j=c-1
                              \pmod{\gcd(k_i,k_j)}.                 \tag{1}
\]
Coprime lengths impose nothing. In particular, regardless of
total size, pairwise coprime lengths suffice.

Through eleven vertices the only noncoprime pairs of odd lengths
greater than one are \(3,3\) and \(5,5\). All binary circular
words of length three or five have a reflection. A minority set
has at most two points and is preserved by reflection through
its midpoint, with any reflection allowed for a constant word.
For two cycles one equation suffices. For three triples, impose
all three equations, choosing even the unused constants freely.
The coefficient determinant is \(-2\) up to sign, a unit modulo
three. This exhausts the possibilities. At length seven there
are already words with no reflection, but a pair of sevens
would cost fourteen vertices.

### The first failure

Take four triples indexed by \(i=0,1,2,3\), each with internal
winning step \(+2\) modulo three. For \(i<j\), set
\[
   A((i,x),(j,y))=[x+y\ne c_{ij}],\qquad
   c_{01}=1,\qquad c_{ij}=0\ \text{otherwise}.
\]
Let \(\pi\) add one within every triple. This gives a legal
\(B\) by the relative permutation description. The four blocks
have respective outdegrees \(7,6,5,4\) in both boards. Hence
every isomorphism fixes each block setwise. Within each block
it must be a reflection, since the directed triangle is reversed.
The unique minority on every cross word now forces
\(p_i+p_j=2c_{ij}-1\pmod 3\). Adding the equations on \(01,23\)
and on \(02,13\) gives different answers for the sum of all
four \(p_i\). There is no isomorphism. With \(c_{01}=0\) instead
the system has a unique solution. Appending any number of linearly
ordered vertices beating the original twelve preserves the
counterexample, since their outdegrees are at least twelve.

## The second column order at five

A nonidentity relative permutation on five names has one cycle
of length three or five. Between it and each singleton all
comparisons are constant. Thus the permutation is itself an
automorphism. Conversely, a symmetric tournament has either a
cyclic triple with uniform external comparisons or is the regular
five, by the [five-name classification](tournament-five-gaussian-diameter-pairing.md).
On a cyclic triple only the backward step works. On the regular
five with winning steps \(1,2\), the required step \(d\) has
\(\{2d,4d\}=\{1,2\}\), so \(d=3\). Both choices work and
generate the full automorphism group. The original name of a
vertex is never used in distinguishing the generator.

* Among the 1,024 labeled boards this yields 160 alternatives
  on triples and 24 on regular fives. Indeed each of the twenty
  3-cycles gives two outside comparisons and one comparison of
  the singletons, hence eight choices. Each of the 24 five-cycles
  gives just one board. The other 840 boards are rigid.
* On the six affine markings the generator has cycle sizes
  \(3+3\) or \(1+5\). No affine group of order twenty contains
  a 3-cycle. A five-cycle fixes just its own Sylow marking,
  since its normalizer has a unique subgroup of order five.
  Thus the four triple types contribute eight lifts and the
  regular five contributes two. The seven rigid types give
  \(7\cdot6=42\).
* For the **affine equivalence** statement restrict the relative
  permutation itself to the chosen affine group. A nonidentity
  possibility is a translation, and reflecting that one cycle
  belongs to the same group. This restriction would miss the
  triples in the preceding symmetry test.
* To encode the second Hamiltonian walk relative to the first,
  use powers of the inverse generator on triples and powers
  of its square on regular fives. These are exactly the positive
  steps of the pair construction. They give an intrinsic unit
  of displacement. They cannot specify a starting point on
  a free orbit. If preservation of the complementary arrows
  matters, use the [five-chord construction](tournament-five-hamiltonian-affine-edits.md)
  with the same relative coordinate.

### Two different binary ranks

For the actual zero-diagonal adjacency matrix the following
table is **FINITE-EXACT** over \(\mathbf F_2\).

| Rank | Labeled | Rigid types | Symmetric types | Affine types |
|---:|---:|---:|---:|---:|
| 3 | 40 | 0 | 1 | 2 |
| 4 | 584 | 4 | 3 | 30 |
| 5 | 400 | 3 | 1 | 20 |

The seven rank-four types cut across the seven rigid types.
The bottom rank has a short explanation. For a kernel vector,
\(0=v^\top A v=\binom{|v|}{2}\bmod2\), so positive weights
can only be \(1,4,5\). Any two independent such vectors whose
sum also has allowed weight span a plane containing the all-ones
vector and a unit vector. No larger space works, since a second
unit or a second weight-four vector would give weight two.
Thus nullity two forces a vertex beating all others and all
outdegrees even. The other four scores sum to six and are at
most three, forcing \(2,2,2,0\). This is the middle placement
of the directed triangle, which conversely has both kernel
vectors. Compare the [unit-diagonal rank formula](euler-binary-tournament-rank-distribution-witt-inversion.md),
where the quadratic form differs by the weight.

For the **phase** matrix of the
[alternating module](tournament-five-alternating-module.md) the
binary ranks are instead \(0,2,4\) with multiplicities \(1,15,36\).
Applying [Theorem 2 on five-frames](quillen-five-frames-and-binary-matrix-ranks.md)
to individual matrices gives \(\lambda=0,0,1\) on these ranks
in the ambient independent linear action. Thus positive
\(\lambda\) there selects exactly the types moved by converse.
For the actual adjacency ranks \(3,4,5\) the values are \(0,1,1\).
Independent changes of basis need preserve neither tournament
matrices nor the fivefold phase identification. Only the rank
test descends here.

## A reading of the supplied manuscript

**Source and scope.** Claude, *Graph Isomorphism in Time*
\(n^{O(\log n)}\), December 2026, supplied 35-page version, SHA-256
41b9e84b870dbe966af188a58e355070b521bd37b47d25ae0501a606c6fabec4.
The following records what the manuscript argues and how it
applies here. This is a reading of the PDF, without a separate
verification of its claimed Lean development, external
classification inputs or priority. Page 2 names Theorems 5.3,
5.5 and 13.1 as assumptions in the machine formalization.

**§§1–2, pp. 1–5.** The output is either empty or an entire
coset taking one string to the other. The claimed deterministic
bounds are \(n^{O(\log n)}\) in general and \(n^{O(\log d)}\)
when composition factors embed in \(S_d\). The Luks recursion
can afford \(b^{O(\log n)}\) branches given shrinkage by \(b\).
For a large alternating action the key move in Figure 1 is to
take a single containing coset, even if its subgroup barely
shrinks. Along one chain those deductions add and there are
at most \(\log_2(n!)\) strict inclusions. A genuine branch
multiplies the subsequent cost.

In Figure 2 fix a square on the \(5\times5\) rook board. The
other four squares in its row and four in its column encode
the sixteen remaining squares by one neighbor in each set.
The two coordinate sets may still interchange. Even distinguishing
them by color would leave the problem of identifying one with
the other. A tournament matrix does this through the diagonal.
The theorem above quantifies when that identification can be
forgotten for deciding isomorphism.

**§3, pp. 5–8.** Figure 3 has eight rows of sixteen bits, the
linear forms \((1,a)\) with \(a\in\mathbf F_2^3\). Independent
row translations can change constant terms, while the linear
change is common. Any three distinct forms are independent.
Their sum is the only dependent completion among five choices.
The checker finds 14 dependent four-sets among 70 and reproduces
the pointwise linear stabilizer sizes \(20160,1344,96,8,8\).
The unread sizes are \(128,112,96,80,64\). The last pin reveals
the relation without reducing the linear stabilizer. This five
is a count of available completions. In contrast, five fifth
roots in \(\mathbf F_{16}\) have a unique dependence using
**all five**, so every permutation of that frame is linear.

The admissible pattern leaves all even permutations on unpinned
points available. This is what allows prescribing most of a map
when testing the pattern elsewhere. A missing three-cycle leads
to five pins where one can exploit simplicity of \(A_5\).

**§4, pp. 8–10.** The comparison turns on how the cost of
obtaining a bipartite isomorphism group combines with later
work and whether the current decomposition is inherited.
The manuscript contrasts its deductions with the larger splits
of Babai and the recursion it attributes to Hajiaghayi and
JafariRaviz. Its open problems concern a faster bound, canonical
forms at the stated bound and removing classification. The
pattern can depend on the first string. Even an exact coset
does not select one member. This is also the distinction between
testing Hamiltonian object orbits and choosing roots on them.

**§5, pp. 10–13.** Thickness measures the largest \(k\ge5\)
with an \(A_k\) section, with default four. The commutator
in Lemma 5.1 prevents a common simple quotient from vanishing
on the intersection of surjecting normal subgroups. The
primitive-group inputs include the O'Nan–Scott cases, the
solvability of outer automorphisms of nonabelian simple groups
and the Cameron exception to the order bound. The window chain
rule uses invariant pieces. The reduction of coset intersection
uses the diagonal in a product action. In particular one may
take the entire independent row and column isomorphism coset
and intersect with the diagonal group. Testing just its first
element is insufficient. The counting condition on coherent
configurations supports the regular digraph argument on pairs
with an additional point available.

**§6, pp. 13–15.** The plain chain count \(\ell\) can spend
an \(A_5\) anywhere. For \(\lambda\) the normal subgroup must
stay transitive on the orbit in question and contain the kernel
on that orbit. Theorem 6.2 bounds \(\lambda\) by \(2\log n-1\),
splitting over blocks and handling primitive cases including
affine, almost simple, diagonal and product actions. For affine
groups the valuation uses 3 or 5 different from the characteristic.
The p. 14 example with two factors is precisely the ambient
256-word action of the [phase model](tournament-five-alternating-module.md)
before quotienting. Its \(\lambda\) is two. After taking common
shifts, only the normalizer is automatically available.
A tournament automorphism group has odd order and cannot itself
supply an \(A_5\) section. The search group can.

**§7, pp. 16–20.** In a giant representation the residual
permutations of parts and their parities fit into a wreath
product on two points per part. A missing cycle is detected
using at most two parts. Reduced instances both avoid the
alternating product in their image and retain a kernel given
by string automorphisms. The latter clause is needed again in
Lemma 11.3. Lemma 7.8 may use **six** pins, five for the
simple group and one to hold another part. After reading
small orbits, the sixty cosets provide the kernel test (7.5).
Either the pattern distinguishes tuples or the obstruction
loses at least one in \(\log|O|+\lambda\). This gives the
\(18\log n\) pin budget. Lemma 7.9 charges small drops per
point in a window, a stronger accounting than counting rounds.

**§§8–9, pp. 20–24.** For a first difference in arity seven,
five pins leave a regular directed relation of degree \(\rho\).
Grow a definable set of size \(d\le m/2\) until \(d\rho\ge m/4\).
Six-point homogeneity handles two test points plus up to four
summation variables in a moment bound. The separation probability
\(1/6000\) makes \(\lceil12000\ln m\rceil\) further tuples
sufficient by the union bound. This existence proof supports
deterministic enumeration. With multiple parts, Theorem 9.1
assumes \(k\ge(10t)^8\), parts of size at least \(k^{3/4}\),
arity \(45t\) or higher and \(40t\)-homogeneity in each part.
The rank bound gives fewer than \(2j\) exceptions per part
after \(j\) individualizations. A higher-arity dependency would
generate quadratically many exceptions. The surviving relation
matches whole parts. The size assumptions exclude an application
to the six markings themselves.

**§10, pp. 24–26.** A first broken homogeneity leads to point
colors, a seven-ary oracle query or a small base. If no part
breaks early, the alternative is a matching across parts.
The resulting coset need only contain the possible isomorphisms.
Intersecting the remaining parity and part action and taking a
preimage gives a proper subgroup or proves emptiness.

**§11, pp. 26–29.** The kernel on columns after fixing the
rows is a Young subgroup, permitting sorting inside classes.
Both simultaneous \(S_n\) and independent \(S_n\times S_n\)
fit, with trivial and full column kernels respectively.
Independent affine groups on five names do not have this property.
Cameron recognition reconstructs coordinates from triples and
distances. The range \(k\ge8\) avoids relying on ordinary
automorphisms at degree six. The partition deficit \(\delta\)
charges for taking apart a product even before a large orbit
shrinks. Lemma 11.8 permits one short-drop child per node with
bounded consecutive length and bounds the tree by \(D^{5i}\)
for initial potential below \(i\).

**§12, pp. 29–32.** Exposing the large alternating factors
first, including diagonally coupled factors, keeps large queries
scarce. Proposition 12.3 treats \(D^7\times Z\) with at most
\(m^3\) queries above \(m^{3/4}\). The five guesses in §12.2
have a different origin from §7. At most four pins expose
a pair color and a final point gives classes. A dominant color
would be self-paired, leading to disjoint cliques or to the
neighbor incidence matrix with a bounded column kernel.
For a configuration refining tournament arrows, every color on
distinct ordered pairs is disjoint from its reverse. Since the
degrees agree, the dominant case is impossible. In a homogeneous
tournament the in- and out-neighbors alone already halve the set.
The final recurrence is
\[
        f(m)\le m^9 f(m/2)+m^{c\log m} f(m^{3/4}).
\]
The second term spends \(9/16\) of the squared-log coefficient
on the recursive call. The stated threshold around \(2^{193}\)
makes this an asymptotic argument.

**§13 and references, pp. 32–35.** The refined potential adds
the alternating loss to the partition accounting, with \(k\le d\)
and the small-drop bound of Lemma 7.9. In the graph reduction,
labels on consecutive distance layers encode which ports are in
use, paired or meet the same new vertex. The reference list
separates the sources for primitive group bounds, Cameron
recognition, concentration and related recursions. The
[even graph comparison](tournament-five-affine-royle-correspondence.md)
is a separate input. Its sign counts flipped edge orientations
on a graph stabilizer. It is neither the parity of a vertex
permutation nor the alternating-section count. There the primes
three and five obstruct equivariance through overlapping families
of graph stabilizers, even though the total orbit counts agree.

## Reproduction

The [checker](../04-computation/experiments/graph_isomorphism_five_tournaments_and_matrices.py)
tests the two figures, all \(1024\cdot120\) relative column
permutations, all simultaneous relabelings including the affine
subgroup, the small reflection equations and all \(6^4\)
degree-compatible maps for each of the three twists at twelve.
The proof through eleven uses the cycle argument, without
enumerating all tournaments of order eleven.

    python3 -B 04-computation/experiments/graph_isomorphism_five_tournaments_and_matrices.py
    python3 -OB 04-computation/experiments/graph_isomorphism_five_tournaments_and_matrices.py
