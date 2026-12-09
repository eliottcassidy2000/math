# The 64-board crossing: Rule 30, open five, reflected six

This merges the [optimal six-probe decoder](../rule30_six_bit_context_optimal_probe_compression_20261209/README.md)
with the [known order-five and order-six blue/black census](../chanpak_reflected_converse_20261129/METAGRAPH.md).
All boards have a marked Hamilton path. Tilings are not isomorphism
classes, and a permutation of the gap labels is in general a change
of coordinates, not an automorphism of the tournament.

## 1. The triangular tiling is literally an edge cube on gaps

Label the fixed path \(0\to1\to\cdots\to n-1\).
For a free comparison \(i<j-1\) assign the bit to the pair of gap
labels \(\{i,j-1\}\). This is a bijection from free chords to the
edges of \(K_{n-1}\). The fixed-path reflection \(J\), obtained by
reversing labels and taking converse, reverses gap labels. It
permutes the free bits without complementing them, since the two
orientation reversals cancel.

* At five vertices, \(K_4\) has six bits: all \(64\) tilings. No
  symmetry quotient has been taken.
* At six vertices, \(K_5\) has ten free bits: all \(1024\) tilings.
  Reversal of the gap labels \(0,1,2,3,4\) has six edge orbits:
\[
 (01,34),\quad(02,24),\quad(03,14),\quad(04),\quad(12,23),\quad(13).
\]
  One bit on each orbit gives exactly \(64\) reflection-fixed tilings.
  Free chord complement pairs them into the known 32 blue lines.

More generally, at order \(2m\) there are \(m-1\) fixed gap edges
and \(m(m-1)\) edge orbits. Open order \(2m-1\) instead has
\((m-1)(2m-3)\) gap edges. Equality, apart from \(m=1\), occurs
only at \(m=3\). Thus levels five and six are the unique such
adjacent even-order dimensional match.

## 2. What the naive deletion forgets

Delete vertex 5, or equivalently gap vertex 4. The six-edge
old board only extends to a J-fixed new board if its bits
on 12 and 23 agree. Every compatible old board has exactly
two J-fixed lifts: 04 is the only missing entire orbit.
The gap 04 represents the actual endpoint comparison \(0,5\).
Its backward orientation closes the displayed path to a
Hamilton cycle. Thus 32 reflected boards close and 32 do not.
The restriction hits only 32 of the 64 old masks.

There is a concrete lossless repair. Keep the old edges
01,02,03,12,13; make new 23 equal to old 12; and put **old 23**
on the new edge 04. Fill the other three new edges by reflection.
This is an exact bijection from the whole old cube to the
reflected cube, and commutes with chord complement. It
does not claim the underlying five-vertex induced board was
preserved: it relocates the one bit that the reflection would
otherwise erase. This is a literal admission-versus-closure split.

## 3. A symmetry-compatible six-probe address

Use \((u,v,w,z,q,r)\) from the three-step Rule 30 decoder. Their
underlying derivative orders are (1,1,2,2,3,3).
Assign them to the six orbits above in order
\[
                         (q,u,r,w,v,z).
\]
The raw Rule 30 swap of its last two input bits fixes the
first four probe responses and exchanges q and r.
On the gap board, the transposition \((1\ 3)\) commutes with J
and exchanges just the first and third orbit, acting trivially
on the other four. Thus this labeled address is equivariant,
not only a cardinality match. The induced permutation on
physical chords is a legitimate coordinate edit. It cannot be
a single fixed underlying tournament vertex relabeling preserving
the marked chart: the arcs forced across every J-fixed tiling
are exactly the directed spine, which has no nonidentity
order-preserving relabeling.

The ordinary blue complement negates all six orbit bits.
It therefore also defines an explicit Rule 30 involution,
by complementing all six probe bits and decoding; in particular
it complements both raw rightmost bits. This is a pairing
on contexts, not actual Rule 30 evolution from a fixed seed.

## 4. Can closure also read the Rule 30 center value?

No encoding that is a bijection to the reflected cube can make
the Rule 30 center value the literal Hamilton-cycle flag.
With the fixed leftmost bit set to zero, the center value has
40 ones and 24 zeros; the cycle flag splits 32/32. At least
eight contexts must disagree. Eight is attainable even
equivariantly as an abstract bijection: in the fixed 32 of the
rightmost-bit swap, the value has 20 ones and closure 16, and
the same is true in the moving 32. In the latter sector
remove two whole size-two orbits rather than four individual
points. Match the resulting balanced values in each sector.

There is a sharper complexity ledger using the actual six probe
bits. Among all balanced affine gates invariant under \(q\leftrightarrow r\),
the smallest mismatch is 24 out of 64. Among all balanced
invariant degree-at-most-two Boolean gates it is 16. The replay
checks the full 17-dimensional space of invariant quadratic
polynomials (include constant, four fixed linear monomials,
one exchanged linear pair, six fixed-variable quadratic products,
four products with q+r, and qr). A minimizer is
\[
                         g=1+w+z+uv .
\]
It is actually implementable in a bijective address: replace
the seam coordinate w by g, leaving the other five keys alone;
recover w by the very same shear. This keeps the symmetry
between the two cubic probes. The minimum eight is for arbitrary
equivariant re-encodings; no claim is made about the best cubic gate.

## 5. The six-vertex class check

Canonicalize each tiling by minimizing its chord mask over all
Hamilton paths in its tournament. Isomorphic tournaments have
exactly the same re-framings, so this enumerates ordinary
isomorphism classes exactly. The replay reproduces 56 classes
and the [classical count of 12 self-converse classes](https://doi.org/10.4153/CMB-1979-004-6).
Their reflection-fixed fibers have sizes
\(1^2,3^2,5^2,7^4,9^2\), where an exponent gives multiplicity.
Keeping Hamilton path count, reflected tiling count and closed
reflected count distinguishes 11 of the 12 response signatures.
The only double fiber has two distinct rigid 17-path classes
(canonical lexical chord masks 8 and 27), both with five reflected
tilings, two closed. Even their sorted scores and directed-triangle
and Hamiltonian cycle totals agree. One-vertex deletion
distinguishes them: the deleted path-count multisets are
\((1,1,9,9,9,9)\) and \((3,3,5,5,9,9)\).
Thus in this order knowing admission and closure is still not
the same as retaining continuation information.

Run the supplied replay for the enumerations and gate checks.
