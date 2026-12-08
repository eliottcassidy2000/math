# Chair44 contacts, the four-sheet fold, and the two sides of aliquot 200

This connects the [repunit Ford–Ferrers readout](../ford_ferrers_ternary_repunit_20261208/README.md),
the [labelled F=U+S exponent boxes](../session84_guarded_unification_20261028/FUS_DIVISOR_FRONTIER.md),
and the [sharp five-slot cubic phase](../pollock_five_slot_mixed_phase_20261208/README.md).
Chair44 is used through [Tsiokos's stated parent-contact closure](https://zenodo.org/records/22792358),
not as a claim of a map from its contact types to divisor cells.

## 1. An exact failed Chair44-style closure law for the bare outline

The relevant mechanism in Chair44 is that the named contacts are
checked after forming and rescaling a parent. A recognizable outline
is not the whole contact language. Here is a sharp control on the
Ford side, with *contacts* restricted to consecutive positions of
the uniform denominator grid as in the preceding note.

Write \(R=ab\), \(b\ge2\), and divide the row into a slabs of b
elementary intervals. In slab \(j\), apply \(x\mapsto ax-j\) and
**redraw/reduce** its fractions, obtaining a b-grid (this is not
Euclidean similarity of the Ford disks). The separate new grids
have \(a2^{\omega(b)}\) tangent edges in total. The old global grid
has \(2^{\omega(ab)}\). Every old tangent edge remains tangent in
its rescaled slab: if each prime-power of \(ab\) was allocated
whole to one of k and k+1, the same holds after dropping to the
prime-power precision of b. Reduction modulo b just subtracts
the slab origin. Therefore the count of **new** tangencies is exactly
\[
a2^{\omega(b)}-2^{\omega(ab)}.
\]
It vanishes only for \(a=1\), or \(a=2\) and odd \(b\):
the equality requires \(a=2^{\omega(a)}\) and disjoint prime
supports for a and b; the only positive a with the displayed
equality are 1 and 2. At \(121=11\cdot11\) the bare grid has
2 such contacts, while the eleven rescaled 11-grids have 22:
**20 new tangencies**. The hidden divisor mass, by contrast,
was **44**. They are different defects of coarsening/reduction.
The arithmetic information that was erased is the fine-scale
denominator allocation, not what the coarse circles look like.

## 2. The 2–3–11 overlap is a literal four-sheet fold

For an odd row size r, map the row of length \(4r\) to the r-grid
by \(x\mapsto4x\bmod1\). On the other side, take rows r and
3r, mapping respectively by \(x\mapsto x\) and \(x\mapsto3x\bmod1\).
Both push forward to **four sheets at each site** \(k/r\).
An explicit marked bijection is: write a cell of the 4r row as
\(k+jr\), \(0\le k<r,0\le j<4\). Sheet 0 goes to cell k of
row r; sheet \(j>0\) to cell \(k+(j-1)r\) of row 3r.
The two projections to a Ford site agree. Without normalizing
the grids by their designated folds, the outlines do not agree.

This is exactly where 2, 3 and 11 meet. At the depth-five repunit
\(R=121\), restoring the missing divisor 11 **before** adjoining
the factor 3 restores rows 11 and 33 in the divisor sum of
\(363=3\cdot121\). Both are proper; they contribute 44 cells.
In the older balanced family \(2^2\cdot3\cdot11=132\), promoting
2 in \(66\) adds the divisor rows \(4,12,44,132\). The proper
row **44** is the other presentation of that same four-sheet
fold with \(r=11\). The equality of arities is special:
if \(p,q\) are primes, a \(p^2r\)-row and rows \(r,qr\) can
have equal sheets on the r-grid only if \(p^2=q+1\), whose
unique prime solution is \(p=2,q=3\) since \(q=(p-1)(p+1)\).

## 3. Why the same signed shape is the cubic extremizer

Over any given Ford site k/r, distinguish four input sheets
and one output address. If the inputs carry equal unit weight
and the signed defect must sum to zero, the only vector is
\((1,1,1,1,-4)\); allowing an overall scale gives its line.
Equivalently it is the fixed line of all permutations of the
four sheets in the zero-sum subspace of five labels.
Its quadratic and cubic coordinates are \(K=10,J=-10\).
It is not just a visual grouping: it is the exact signed
bookkeeping vector of this normalized four-to-one fold.
By the earlier sharp inequality it saturates \(10J^2=K^3\).
These statements do not assign a cubic invariant to the
Chair44 tile.

The balanced \(p^2qr\) exponent box gives a second source of
four **labelled** sheets: the repeated-prime face has positions
\(p^2,p^2q,p^2r,p^2qr\), indexed by the two free Boolean coordinates.
Deleting the top endpoint leaves three proper nonsquarefree
divisors, balancing the three proper prime divisors in
\(F=U+S\) (the latter are already squarefree).
In a squarefree rank-n box a one-prime promotion creates
\(2^{n-1}-1\) new proper nonsquarefree positions, so this balance
forces n=3. Thus both mechanisms naturally produce four
before a marked endpoint is read, but the accounting is
different: the cubic fold **sums** a signed vector, whereas
the divisor balance compares **cardinalities** of labelled subsets.
In both, erasing the marked exception loses the predicate.

## 4. 200 is between two balanced witnesses, not itself one

The two neighboring balanced sources are
\[
132=4\cdot3\cdot11,\quad 140=4\cdot5\cdot7,\qquad
\sigma(132)=\sigma(140)=7\cdot48=336.
\]
The equality is \((3+1)(11+1)=(5+1)(7+1)=48\);
their promoted faces each carry \(4\cdot48=192\) cells.
Subtracting the sources gives \(204\) and \(196\), exactly
\(200\pm4\), with the order reversed. The shape survives;
the aliquot height depends on which marked top term is removed.

But 200 itself is in a different pair of arithmetic families.
The exact fibers are
\[
s^{-1}(44)=\{2\cdot41,43^2\},\qquad
s^{-1}(200)=\{2\cdot197,199^2\}.
\]
The source of the twin pair in each fiber is all-order:
\(s(2p)=p+3\) for odd prime p, and \(s(q^2)=q+1\) for prime q.
The two reads are equal exactly when \(q=p+2\).
The converse here concerns those two prescribed shapes,
not a claim that every twin prime output has only two preimages.
For these particular two targets the replay certifies no extra
sources. Any composite with \(s(n)=S\) is at most
\((S-1)^2\), since the quotient by its least prime factor is a
proper divisor at least \(\sqrt n\), and there is also the divisor
1. The same bounded sieve verifies 132 and 140 are the only
\(p^2qr\) sources with output in [196,204]. Neither source
of 200 is balanced. Separately \(s(200)=265\), which is a
forward edge and not part of the inverse fiber.

The broad lesson is not that 44 names the same object every
time. Coarsened contacts (2 versus 22), weighted divisor sheets
(44), and signed extrema (−4 against four units) are three
distinct observables. The last two now have a literal shared
marked address at 11, and the first tells us exactly why an
outline alone cannot implement the contact-closure argument.

Replay: node replay.cjs verifies the finite contact controls, the
two integral presentations of the 44 fold, and the absolute
aliquot fibers and flanks.
