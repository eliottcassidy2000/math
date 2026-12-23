# Six markings remove the obstruction in the tournament and even graph correspondence

**PROVED.** For a permutation group \(G\) on five names, there is
a \(G\)-equivariant map from tournaments to \(G\)-even graphs
inducing a bijection on \(G\)-orbits **exactly when**
\(A_5\not\le G\). If \(G\) must still act transitively on the names,
the maximal working groups are precisely the six affine groups of
order twenty. These are the vertices of the
[exceptional \(K_6\)](tournament-five-petersen-circulation.md).
We give an explicit map at each vertex, including its inverse on types.

**PROVED with a finite-exact certificate.** For arbitrary binary
\(5\times5\) matrices, retain the diagonal, the positions of the
asymmetric pairs and the values on the symmetric pairs. The only
obstruction under simultaneous permutation of rows and columns
by \(S_5\) occurs on tournaments with constant diagonal. This
statement requires the map to preserve those retained data.

## Which parity?

Orient the edges of a simple graph \(X\) arbitrarily. For
\(g\in G\cap\operatorname{Aut}(X)\) let \(\epsilon_X(g)\) be
\((-1)\) to the number of edges whose direction is reversed by
\(g\). Reorienting one edge toggles two contributions, so this
sign does not depend on the orientation. It is a character.
Call \(X\) **\(G\)-even** when this character is trivial.
The condition concerns edge directions. An even graph in this
sense can have vertices of odd degree or contain odd permutations
in its automorphism group.

**CITED.** [Royle, Praeger, Glasby, Freedman and Devillers,
*Tournaments and even graphs are equinumerous*](https://doi.org/10.1007/s10801-022-01197-0)
prove the equality of type counts for \(G=S_n\) in *Journal of
Algebraic Combinatorics* 57 (2023), 515–524, confirming a conjecture
of von Brömssen. The [subgroup and Sylow refinement, THM-4721](../01-canon/theorems/THM-4721-twisted-burnside-on-odd-fixed-point-sets-sylow-refinement-of-even-graphs-and-tournaments-components-walsh-basis.md)
and the [full-group obstruction, THM-4722](../01-canon/theorems/THM-4722-no-equivariant-bijection-tournaments-even-graphs-for-every-n-sylow-hall-violator.md)
are the starting points here. We include the counting argument to
specify the relative version used throughout.

## Why exactly the six transitive choices

Let \(D\) be any \(G\)-invariant edge set. Orientations of \(D\)
and \(G\)-even subgraphs of \(D\) have equally many \(G\)-orbits.
For each \(g\), pair orbits in \(D\) on which a power of \(g\)
swaps the endpoints contribute zero to both fixed-orientation
count and signed subgraph count. Indeed on such an orbit the
product of orientation signs around the orbit is negative.
Every other pair orbit contributes two to both. Average over
\(g\), using the fact that the average of a sign character on
a stabilizer is one or zero according as it is trivial or not.

For \(D=K_5\) and a Sylow \(p\)-subgroup \(P\) of \(G\), with
\(p=3\) or \(5\) dividing \(|G|\), the same equality holds for
orbits whose stabilizer contains a conjugate of \(P\).
Here are the details of this refinement.

* On the \(P\)-fixed objects it suffices to count orbits under
  \(N=N_G(P)\), by Sylow conjugacy inside the stabilizer. Also
  \(N\)-evenness is equivalent to \(G\)-evenness there. Indeed
  if the sign on the stabilizer is nontrivial then its kernel
  contains \(P\). Any negative element can be multiplied by
  an element of the kernel so as to normalize \(P\), again by
  Sylow conjugacy.
* For \(g\in N\) of odd order, \(\langle P,g\rangle\) has odd
  order and one has two choices per pair orbit, with all signs
  positive. For even order \(g\) there is no fixed tournament.
  To cancel signed graph contributions take the antipodal pairs
  \(Y\) of one even cycle of \(g\). These form one orbit with
  negative sign. The symmetric difference of \(aY\) over \(a\in P\)
  is invariant under both \(P\) and \(g\) and has negative sign
  under \(g\). Indeed, for any graph \(Z\), let \(r(s,Z)\) count
  inversions of its edges modulo two relative to the increasing
  orientation. The rule \(r(st,Z)=r(t,Z)+r(s,tZ)\) gives
  \(r(g,aY)=r(g,Y)+r(gag^{-1},Y)-r(a,Y)\). The last two terms
  cancel on summing, and \(|P|\) is odd. Toggling the resulting
  invariant graph reverses the sign.

A map from a transitive \(G\)-set to another exists exactly when
the source stabilizer is contained in a conjugate of the target
stabilizer. Indeed the image of one point determines the whole
map, and that image must be fixed by the source stabilizer.

Tournament stabilizers have odd order since an involution would
reverse a pair. If at most one of 3 and 5 divides \(|G|\),
every nontrivial tournament stabilizer is a Sylow subgroup for
that one prime. Match those orbits first using the refinement,
then pair the remaining free orbits with all remaining targets.
This proves existence, without claiming uniqueness.

If both primes divide \(|G|\), the tournament orbits with a
3-symmetry and with a 5-symmetry are disjoint. Any subgroup of
\(S_5\) containing both has order \(15,30,60\) or \(120\).
The normalizer of a 5-cycle subgroup consists of the twenty
affine maps on its cyclic labels, so the number of Sylow 5-subgroups
cannot be one. It must be six, excluding order 15. At order 30
their 24 nonidentity elements force a unique Sylow 3-subgroup.
Its three-point support could not be invariant under a 5-cycle.
The index-two subgroup of \(S_5\) is \(A_5\), since the transpositions
are conjugate and generate \(S_5\). Thus both primes occur exactly
when \(A_5\le G\). The two corresponding families of graph orbits
overlap at least at the empty graph. Their union is too small to
receive the two disjoint families of tournament orbits injectively,
by the separate Sylow counts.

Finally a transitive \(G\) has \(5\mid |G|\). In a working group
\(|G|\) divides 40, so the number of Sylow 5-subgroups divides
eight and is one modulo five. Thus \(G\) preserves the marking
given by its unique Sylow 5-subgroup. There are \(24/4=6\) such
subgroups and each normalizer has index six. This proves minimality
of the number of markings among choices preserving vertex transitivity.
Fixing one individual name also removes the obstruction, at the
expense of transitivity.

The two primes 3 and 5 likewise distinguish \(A_5\) in §3.3 of
the supplied *Graph Isomorphism in Time* \(n^{O(\log n)}\).
That argument uses a prime different from the characteristic to
bound multiplicities in affine groups. Here the two primes witness
overlapping stabilizer families. Neither proof uses the other's
conclusion.

## An explicit Gaussian map for all 52 affine types

Fix a marking with coordinates in \(\mathbf F_5\), and let
\(G=\operatorname{AGL}(1,5)\). At midpoint \(j\) take signs
\(X_j,Y_j\) for the comparisons in directions \(+1,+2\),
respectively, with plus meaning forward. Use the
[phase-square construction](tournament-five-gaussian-phase-squares.md):
\[
  \mathrm i^{w_j}=(X_j+\mathrm iY_j)/(1+\mathrm i).
\]
Multiplication of the names by two adds one to each digit on
the transported sites. Apply the unique multiplier \(2^r\)
making \(\sum w_j=0\bmod4\). From the normalized digits
\(w_j=a_j+2b_j\) form \(c_j=b_j\oplus(|a|/2\bmod2)\).
This gives arbitrary even-weight binary words \(a,c\) of length
five. The formulas invert directly. The only remaining freedom
on types is simultaneous translation.

For the graph output put occupancy bits \(a_j\oplus u\) and
\(c_j\oplus v\) on those same unordered pairs, using constants
\(u,v\in\{0,1\}\) specified below. Undo the **same** normalizing
multiplier on the graph. The two constants are exactly the
parities of the two occupancy words. On graphs, multiplication
of the sites by \(-2\) swaps the step sets. Write \(S\) for the
operation on \((a,c)\) which swaps words and takes sites to
\(-2j\). On graphs this operation also swaps \(u,v\).

A nonzero even word has a unique reflection center, the midpoint
of its two ones or the missing site among four ones. Define its
type as 1 for the pair at offsets \(\pm1\), 2 for \(\pm2\), and
3 for all four offsets. Use type 0 for the zero word. Set
\(h=\operatorname{type}(a)\) and \(k=(1\,2)\operatorname{type}(c)\).
Then \(S\) interchanges \(h,k\). If both centers exist and differ,
let \(\delta\) be the second center minus the first. Under \(S\)
this becomes \(2\delta\). Otherwise a common center exists.

| Condition | Order of the orbit under \(S\), modulo translations | Rule for \(uv\) |
|---|---:|---|
| Distinct centers | 4 | \(00,10,11,01\) for \(\delta=1,2,4,3\), respectively |
| Common center, \(h\ne k\) | 2 | \(00\) if \(h<k\), \(11\) if \(h>k\) |
| Common center, \(h=k\) | 1 | \(00\) |

The order and signs in this table are conventions, chosen to use
the same quadrants as the phase-square map. The resulting map
commutes with every affine relabeling. Indeed if the names are
changed by \(j\mapsto2^d j+e\), the new normalizing exponent is
\(r-d\bmod4\). The normalized input changes only by translation,
the table is translation invariant, and undoing normalization
restores the requested relabeling of the output. Transporting
the rule to all six markings therefore gives an \(S_5\)-equivariant
map of **marked** structures.

### Why the table works and how to invert it

If the two words are not both zero, no nonzero translation
stabilizes the pair. A reflection stabilizes the graph exactly
when a common center exists. It reverses both positive step
directions and so has sign \((-1)^{u+v}\). Thus in the common
center case \(u=v\) is necessary. If also \(h=k\), an order-four
multiplier about the center stabilizes the graph when \(u=v\).
It reverses the direction on just one step set, so its sign
requires \(u=v=0\). These conditions suffice since all nonidentity
multipliers have order two or four, and translations preserve
both directions. For two zero words the same test applies with
every center available.

Hence for each orbit of pairs under \(S\), the allowed parity
pairs are exactly four, two, or one, respectively. On a common
center orbit they are unchanged by swapping the bits. On a
four-orbit first transport the pair to \(\delta=1\). In that
frame the four table entries become \(00,01,11,10\), still all
different. To invert a graph extract the two parities, remove
them, and try the four powers of \(S\) with their corresponding
parity swaps. Exactly one translated pair type satisfies the
table. Recover its tournament digits. This gives a bijection on
types with the following labeled multiplicities.

| Number of types | Tournament orbit size | Graph orbit size | Preimages of each labeled graph |
|---:|---:|---:|---:|
|36|20|20|1|
|12|20|10|2|
|3|20|5|4|
|1|4|1|4|

The final line is the regular translation-invariant tournament
orbit mapping to the empty graph. In total, 1,024 tournaments map
onto 856 affine-even graphs. On the 36 moving types, tournament
converse negates \(\delta\) after aligning centers by reflection,
and the table complements both parity bits. Thus its graph
counterpart is complementation there and identity on the other
sixteen types. The construction retains one of the six markings.
Its target can be even under that marking while odd under full
relabeling.

## The binary square matrix extension

For any binary square matrix \(B\), allow simultaneous permutations
of rows and columns. Retain the diagonal as vertex colors, and
on each unordered off-diagonal pair retain its state \(00,11\)
or asymmetric. Write \(D\) for the asymmetric support, and \(H\)
for the stabilizer of the retained data in the allowed group.
The remaining entries orient \(D\), with \(i\to j\) when
\(B_{ij}=1,B_{ji}=0\). The equal pairs are never oriented.
Replace the orientations by an \(H\)-even subgraph of \(D\).
This gives two equally large sets of types for **all sizes**, by
the signed count above applied to \(H,D\), then summing over
retained data up to relabeling.

If we want an equivariant map preserving the retained data and
bijective on types, it is necessary and sufficient to have the
corresponding \(H\)-equivariant map over each representative of
the retained data. Necessity follows by restriction. Sufficiency
follows by transporting the chosen map from each representative.
The ambiguity of transport lies in \(H\), under which the map
commutes.

**FINITE-EXACT.** With five names and arbitrary \(H\le S_5\),
the only failing pairs \((H,D)\) are
\[
       (S_5,K_5)\ \text{with matching deficit one},\qquad
       (A_5,K_5)\ \text{with matching deficit two}.
\]
For full simultaneous relabeling and \(D=K_5\), the stabilizer is
the subgroup preserving the diagonal coloring. It contains
\(A_5\) precisely when that coloring is constant. Thus those two
constant-diagonal cases exhaust the obstruction under \(S_5\).
With an affine marking, all retained data admit the map. The
corresponding total orbit counts of binary matrices with freely
varying diagonal are 291,968 under \(S_5\) and 1,679,840 under
the affine group. These follow independently by averaging
\(2^{\#\text{cycles on ordered pairs}}\).

The [checker](../04-computation/experiments/tournament_five_affine_royle_correspondence.py)
first verifies all 20,480 relabeling equations and compares the
image with all affine-even graphs directly by inversion parity.
It then generates subgroups from the trivial group by adjoining
one permutation at a time, retaining one representative up to
conjugacy and recording the full conjugacy class. Every subgroup
is reached this way, as one may conjugate the next generator
along with its predecessors. There are 156 subgroups in nineteen
classes and 1,358 invariant supports across those representatives.
If no element reverses the two ends of any edge in \(D\) while
preserving that edge, orient one representative of every edge
orbit and transport it. Flipping this invariant orientation on
a subgraph gives the desired equivariant bijection, with every
subgraph admissible. For the other 194 tests, enumerate all
orientations, subgraphs and stabilizers and use augmenting paths
for the stabilizer containment matching. Orbits of orientations
with trivial stabilizer can fill any unused target orbits. The
deficits concern this equivariance requirement alone.

    python3 -B 04-computation/experiments/tournament_five_affine_royle_correspondence.py
    python3 -OB 04-computation/experiments/tournament_five_affine_royle_correspondence.py

## A natural basis after quotienting the Hamiltonian objects

**PROVED with a finite-exact determinant.** Consider a tournament
with a distinguished open Hamiltonian path or a distinguished
directed Hamiltonian cycle. On the cycle retain direction and
forget the starting cut. Identify by every renaming that carries
one distinguished object to the other. This changes the
[42 open paths and 10 cycles](tournament-five-gaussian-ternary-ladder.md)
on representatives to **32 open types and eight cycle types**.
Despite that loss the resulting forty objects index a basis of
the quotient of all affine tournament statistics by the ordinary
ones. Adding the twelve ordinary diameter-path statistics gives
a basis of all 52 affine statistics.

In travel order \(0,1,2,3,4\), mark the chords by
\(b_i=[i\to i+2]\), indices modulo five. The edges \(i\to i+1\)
are prescribed for \(0\le i<4\), and the last comparison is
determined by whether the path closes. Hence all 32 binary words
occur in the open case. In the cycle case the only ambiguity is
cyclic shift, leaving \(2+(32-2)/5=8\) necklaces.

For each affine type \(T\) and a naming within its marking, put
\(x_i=[i\to i+1]\) and \(y_i=[i\to i+2]\) **on \(T\)**.
These are the two steps interchanged up to sign by the Gaussian
quarter-turn. Compare each source chord with both steps from
the same site. With \(m=4\) for an open path and \(5\) for a cycle,
set
\[
 B_m(x,y;b)=\sum_{i=0}^{m-1}x_i+
               \sum_{i=0}^4 \left([x_i=b_i]+[y_i=b_i]\right),
 \qquad
 V_{m,b}(T;z)=\sum_{\pi\in\operatorname{AGL}(1,5)}
                 z^{B_m(x(\pi T),y(\pi T);b)} .
\]
The first term counts agreements with actual travel steps.
The rule of testing each chord twice is a choice. The sum
includes each of twenty namings with multiplicity. It is invariant
under affine changes of \(T\), and for a cycle rotating \(b\)
merely reindexes the translations in the sum.

On each ordinary class subtract the first affine entry from
the remaining entries of a statistic and keep only the differences.
This kills exactly the space of ordinary statistics. There are
\(7\cdot5+5\cdot1=40\) remaining coordinates. Let \(D(z)\)
be the square matrix with these coordinates as rows and the
\(V_{m,b}\) as columns. Its determinant is
\[
 50 z^{102}(z-1)^{204}(z+1)^{112}
       (z^2+1)^6(z^2+z+1)^6 R(z),
\]
where \(R\) is reciprocal of degree 24. Its coefficients starting
in degree zero and continuing through degree twelve are
\[
 1,11,60,228,666,1600,3291,5928,9533,13732,17862,20877,22034.
\]
For the sign convention use bits in increasing lexicographic
pair order starting at the low bit, one for the lower name
winning. Order ordinary classes by their least mask and the affine
types within each by their least mask. Order open words followed
by cycle words by increasing mask with \(b_0\) the low bit, using
the least rotation in the cycle case.

The degree bound is \(32\cdot14+8\cdot15=568\) by columns.
The checker evaluates both sides by integer arithmetic at all
569 integers from \(-284\) to 284, proving the identity. It checks
the cycle invariance on all five choices of starting cut. For
speed it uses python-flint when available, with a standard-library
fraction-free fallback also tested at \(z=2\). Every coefficient of
\(R\) is positive. Thus for every \(z>0\), \(z\ne1\), these forty
classes give a basis modulo ordinary statistics.

### Why 204 is the exact additional Walsh cost

In the signed Walsh basis, each surviving support orbit gives
one invariant coordinate, in degree the number of its edges.
The survival condition is precisely relative evenness under the
given group. By the [cycle-flow computation](tournament-five-gaussian-cycle-basis.md)
the degree sums are 256 for the affine group and 52 for the full
group. Since the ordinary subspace is graded, the quotient has
degree sum \(256-52=204\). For \(z=1+t\), the coefficient of
\(t^r\) in \(V_{m,b}\) is a polynomial of degree at most \(r\)
in the ten signs of \(T\), by the binomial formula and linearity
of the exponent in those signs. Thus a coordinate of degree \(d\)
in the graded quotient forces at least \(d\) powers of \(t\).
The determinant proves simultaneous sharpness.

Adjoin the twelve [ordinary diameter columns](tournament-five-gaussian-diameter-pairing.md)
at the same weight. Keeping one undifferenced row per ordinary
class above the forty difference rows gives a block triangular
matrix, with an ordinary determinant of order 52 and the quotient
determinant of order 204. Its total order **256** is exactly the
sum of the degrees of the 52 affine-even graphs. This supplies
a linear replacement for the lost twelve parameters. It does not
give each path or cycle on an unmarked representative a separate
affine lift.
