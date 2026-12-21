# Eight-cycle circulations distinguish the tied score sequences of five-vertex tournaments

**PROVED with a finite-exact census.** The 125 octagons of each
[girth-eight Petersen chart](shannon-125-self-dual-petersen-lee-diameter-12.md)
give an isomorphism test for tournaments on five vertices. Place the
tournament in each of the six affine markings. Count the markings in
which exactly 100 octagons have a three-to-one horizontal orientation
and the remaining 25 split two-to-two. Call this number \(h\).
The **sorted outdegrees together with \(h\)** distinguish all twelve
classes. In particular \(h=0,1,3\) separates the three classes with
scores \(1,2,2,2,3\).

The construction uses the horizontal orientations as additional data.
The undirected diameter is the same for every assignment on a fixed
graph. Its value of twelve gives no classification by itself.

## The horizontal orientations

Use the [marked family](shannon-27-125-petersen-cubic-lift-girth-duality.md)
of generalized Petersen graphs \(G(125,k)\) with \(k=2\bmod5\), including
the self-dual \(k=57\). For the 21 girth-eight choices, reduce both shores
modulo five and contract the five resulting spokes. Each unordered
pair of distinct residues occurs once in the resulting \(K_5\), either
as an outer step of size one or an inner step of size two. Thus orienting
the horizontal edges periodically modulo five is equivalent to giving a
labeled tournament. The spokes remain unoriented. There are no ties.

Write \(x_{ij}=-x_{ji}=1\) if \(i\) beats \(j\), and
\(X_i=x_{i,i+1},\ Y_i=x_{i,i+2}\). The commuting octagons on the
cover project to the oriented quadrangles
\[
             q_i=(i,i+1,i+3,i+2),\qquad i\in\mathbb F_5,
\]
each 25 times. Read the signed half-sum of the four horizontal
comparisons in traversal order,
\[
       c_i=(X_i+Y_{i+1}-X_{i+2}-Y_i)/2,\qquad E=\sum_i c_i^2 .
\]
The sum of the \(c_i\) vanishes. Thus \(E=4\) requires four entries
of absolute value one and one zero. A single entry of absolute value
two with all others zero is impossible. This proves the octagon
interpretation of \(h=\#\{E=4\}\).

## Six markings make an antisymmetric circulation on \(K_6\)

An affine marking is a bijection of the vertices with \(\mathbb F_5\)
modulo changes \(i\mapsto ai+b\), \(a\ne0\). There are six.
Translations preserve the five ordered quadrangles as a set, and
multiplication by two rotates the step word \((1,2,-1,-2)\).
Hence the cyclic orientations are well defined in every marking.

The six markings correspond to the six order-five subgroups of \(S_5\)
by taking the translation subgroup. Its normalizer is precisely the
affine group, since a relabeling normalizing translation by one takes
each successive difference to a common nonzero difference. For a fixed
marking the translations permute the other five transitively. Indeed
a translation of order five fixing another marking would belong to
its affine group, whose only elements of order five are its own
translations. Thus \(S_5\) acts transitively on pairs of distinct
markings.

There are fifteen unoriented quadrangles on \(K_5\), three per omitted
vertex. Each occurs twice among the \(6\cdot5\) readings, by transitivity
of \(S_5\) on quadrangles. Thus every pair of markings shares exactly
one, by the pair transitivity just proved. A reflection of a quadrangle
interchanges its two markings since it reverses the traversal and
cannot preserve either marked orientation. Consequently if \(C_{ab}\)
is the reading in marking \(a\) of its shared quadrangle with \(b\), then
\[
             C_{ab}=-C_{ba},\qquad \sum_b C_{ab}=0 .
\]
This is a signed circulation on the edges of \(K_6\), with possible
zero entries. Its squared weighted degrees are the six energies.
No orientation is assigned to a zero entry.

## Exact reconstruction and its loss

Choose one direction on every edge of \(K_5\) and on each of the
fifteen quadrangles. Let \(B\) be the vertex-edge incidence matrix
with \(+1\) at the tail, and \(L\) the quadrangle-edge matrix of
signed traversal. For any real skew edge weight \(x\) write \(D=Bx\)
and \(c=Lx/2\). In this notation
\[
   L^\top L=10I-2B^\top B,\qquad
   5x=B^\top D+L^\top c .                                      \tag{1}
\]
Indeed the diagonal on the left is six. Disjoint edges occur together
twice with opposite relative signs. Two incident edges occur twice,
and the traversal enters and leaves the common vertex, giving minus
twice the corresponding incidence product.

In particular two tournaments on the *same labeled set* have
identical signed circulations exactly when equal or related by
reversal of a single directed cut. For \(L(x-x')=0\), equation (1)
makes \((x-x')/2\) a gradient. Its entries are \(0,\pm1\).
Completeness forces the potential to be constant or to have two
values a unit apart. In the latter case every cross edge went from
the high value to the low value and has been reversed. Conversely
the difference for such a reversal is a gradient, with zero sum on
every quadrangle.

If there are \(m\) strongly connected components, the fiber has
exactly \(m\) members. The components are linearly ordered with all
arcs from earlier to later. No directed cut can split a component,
and any proper nonempty initial segment gives such a cut. Reversing
it rotates this order. The labeled census gives 728 different arrays,
with 544, 120, 40, 24 fibers of sizes 1, 2, 3, 5 respectively.

For the outdegrees \(d_i\) and number \(t\) of cyclic triples,
\(D_i=2d_i-4\), and \(10-t=\sum_i\binom{d_i}{2}\) by counting
transitive triples at their source. So
\[
       \sum_a E_a=\tfrac12\|Lx\|^2
       =50-\sum_i(2d_i-4)^2=10+8t.                             \tag{2}
\]
The total forgets how the energy is apportioned. The table shows
where this matters.

## The six isotropic lines and the step 57

In the score quotient
\[
  V=\{v\in\mathbb F_5^5:\sum_i v_i=0\}/\langle\mathbf1\rangle,
        \qquad Q([v])=\sum_i v_i^2 ,
\]
the class \([d]\) is determined by the signed circulation. Indeed
reducing (1) modulo five gives all differences \(D_i-D_j\), hence
all \(d_i-d_j\). Also \(Q([d])=-2t\bmod5\) by (2).
The 125 values form a three-dimensional vector space over
\(\mathbb F_5\). The cyclic cover indices form a different group of
the same size.

In coordinates indexed by \(\mathbb F_5\), each element of \(V\)
has a unique representative \(v(i)=Ai+Bi^2+Ci^3\). Interpolate in
degree at most four. The zero-sum condition kills the quartic
coefficient since \(\sum i^4=-1\bmod5\), and we discard the
constant. This gives \(Q=-(2AC+B^2)\). The quarter-turn
\(i\mapsto57i\) of the self-dual chart reduces to multiplication
by two. Its pullback on these coordinates is
\((A,B,C)\mapsto(2A,-B,-2C)\).

There are exactly six isotropic lines. If \(A\ne0\), normalize
it to one and \(B\) determines \(C\). When \(A=0\) only the
\(C\)-axis remains. Each affine marking gives such a line by
taking the vector of its five labels. Its square sum is zero,
and equality of lines means the labelings differ by an affine
change. This identifies the six markings intrinsically.

At a fixed marking exactly 24 labeled tournaments have zero
energy. Indeed \(2c_i=z_{i+1}-z_i\) for
\(z_i=Y_i-X_i-X_{i+1}\). Constant \(z=\pm3\) forces a single
word per sign. At \(z=1\) the plus positions of \(X\) form an
independent set of the pentagon and determine \(Y\). This gives
\(1+5+5=11\) choices, with another eleven for \(z=-1\).
Four solutions are the uniform choices of the signs of the two
steps, all regular. The other twenty are the transitive orders
in affine progression. To see this, the order \(0,1,2,3,4\)
has constant \(z\), and all its twenty affine images are distinct.
For a transitive tournament the unique zero-energy marking is
therefore the line \(\langle[d]\rangle\). For a regular one the
charge vanishes, but the translation subgroup of the regular
tournament gives that marking. Its uniqueness also follows
from the census below.

## The 52 types on the self-dual cover

The four-versus-two octagon incidence identifies the spokes even
on the unmarked graph. Any isomorphism preserves their matching
and either preserves or exchanges the two remaining 125-cycles.
The same index permutation acts on both shores. For a shore-preserving
isomorphism \(G(125,k)\to G(125,k')\), the outer cycle forces
\(i\mapsto\pm i+b\), requiring \(k'=\pm k\).
Exchanging shores forces \(i\mapsto\pm k'i+b\) and \(kk'=\pm1\).
For the marked step list \(k,k'=2\bmod5\), the two alternatives
reduce to \(k'=k\) and \(k'=-k^{-1}\). Both work. Thus the 21
marked girth-eight choices give eleven unmarked graphs.

At the fixed step \(57\), automorphisms induce the full group of
twenty affine permutations on the five residues. At the other
twenty steps the induced group on a fixed graph is the dihedral
group of order ten. The classification here allows graph symmetries
that interchange the two shores whenever they exist.
For the affine action, four nonidentity translations each fix the
four uniform orientations, and the other fifteen nonidentity
permutations have even order and fix none. A nontrivial involution
cannot preserve a tournament as it reverses a pair. Orbit counting
gives \((1024+4\cdot4)/20=52\) for \(57\), and \(104\) at
each other step. Forgetting the affine marking permits all vertex
permutations and leaves twelve.

## Finite-exact classifier

The representative bits use lexicographic pairs \(01,02,\ldots,34\),
one for the smaller index beating the larger. We take the least
word in each \(S_5\)-orbit. The final column counts distinguishable
lifts of this class on the self-dual cover. On a non-self-dual
girth-eight cover each number doubles.

| Representative | Sorted scores | \(h\) | Six energies in increasing order | Labeled | Affine |
|---|---|---:|---|---:|---:|
|0000000000|01234|0|0,2,2,2,2,2|120|6|
|0000000010|01333|3|2,2,2,4,4,4|40|2|
|0000001001|02224|3|2,2,2,4,4,4|40|2|
|0000001000|02233|3|2,4,4,4,6,6|120|6|
|0001000011|11134|3|2,2,2,4,4,4|40|2|
|0001000001|11224|3|2,4,4,4,6,6|120|6|
|0001000000|11233|0|2,6,6,6,6,8|120|6|
|0001000010|11233|1|2,4,6,6,8,8|120|6|
|0001001000|12223|0|2,6,6,8,10,10|120|6|
|0001010001|12223|1|2,4,8,8,10,10|120|6|
|0001010000|12223|3|4,4,4,10,10,10|40|2|
|0011001000|22222|0|0,10,10,10,10,10|24|2|

Energy alone has nine possible spectra. This is sharp even if
the signed array is retained modulo relabeling. The three rows
with spectrum \(2,2,2,4,4,4\) rotate a cyclic triple and two
singletons as components. The two rows with spectrum
\(2,4,4,4,6,6\) rotate a strong four and a singleton. In each
case these rotations are directed cut reversals, invisible to the
entire signed array. No other rows have equal spectra.

The [checker](../04-computation/experiments/tournament_five_petersen_circulation.py)
enumerates all 25 marked steps, all simple cycles of length at most
eight up to translation of the start, and all 1,024 tournaments
under all 120 permutations. It independently checks the cut fibers,
(1), (2), signed cancellation, the affine and dihedral counts, and
the score-charge census. Run from the repository root.

    python3 -B 04-computation/experiments/tournament_five_petersen_circulation.py
    python3 -OB 04-computation/experiments/tournament_five_petersen_circulation.py
