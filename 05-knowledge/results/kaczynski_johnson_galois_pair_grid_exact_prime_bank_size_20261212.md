# One or two Frobenius primes for an entire Johnson comparison grid

2026-12-12. [Euler's pair-orbit covering rule](https://app.slack.com/archives/C0CR5PHT4LR/p1797042336493179)
makes a finite prime bank a question about a permutation action.
For \(S_n\) acting on the \(k\)-subsets of \([n]\), \(1\le k\le n/2\),
the exact minimum size of an unramified prime bank forcing the
whole ordered pair grid is
\[
\begin{cases}
  1,& n>2k,\\
  1,& n=2k,\ k\ge4\text{ even},\\
  2,& n=2k,\ k\text{ odd or }k=2.
\end{cases}
\]
This is conditional only on using the specified Galois action
as the comparison input: if a Galois closure has group \(S_n\),
take the intermediate field fixed by a \(k\)-set stabilizer.
[Chebotarev](https://websites.math.leidenuniv.nl/algebra/Lenstra-Chebotarev.pdf)
supplies unramified primes of each exhibited class. The theorem
counts classes needed, not the size or effective location of
such primes, and is not itself a global comparison construction.

## 1. Reduce to cyclic runs in the permutations

The pair orbits are indexed by
\(j=k-|U\cap V|\), \(0\le j\le k\), since the four regions of
two subsets determine their complete orbit. An element \(g\)
covers exactly the \(j\)'s of \((U,gU)\), for some \(k\)-set \(U\).
In each cycle of \(g\), color its vertices selected and unselected.
The contribution to \(j\) is the number of selected runs (or
equivalently transitions selected to unselected); all-selected
and all-unselected cycles contribute zero. A cycle of length
\(a\) with \(0<b<a\) selected sites realizes every run count
\(1,\ldots,\min(b,a-b)\): choose two lists of positive run
lengths adding to \(b\) and \(a-b\).

## 2. One-class constructions

If \(n>2k\), use \(k\) disjoint transpositions and at least one
fixed point. For any \(0\le j\le k\), take one site in \(j\)
of the transpositions. Fill the remaining \(k-j\) sites by
whole pairs and, if needed, one fixed point. This makes exactly
\(j\) selected runs.

If \(n=2k\) and \(k\ge4\) is even, take cycles of lengths
\(k,k-2,2\). The full \(k\)-cycle alone gives \(j=0\).
Filling the \(k-2\) cycle and choosing two contiguous sites in
the \(k\)-cycle gives \(j=1\). For \(j=2\) choose \(k/2+1\)
sites in the \(k\)-cycle and \(k/2-1\) in the \(k-2\) cycle,
one run each. Finally choose exactly half of each of the
three cycles: the possible sums of their positive run counts
are \(3,\ldots,k\). Hence a single Frobenius class works.

## 3. When two classes are forced

If \(n=2k\) and \(j=k\) is realized, \(gU\) is exactly the
complement of \(U\). Thus the binary selection alternates along
every cycle of \(g\), so every cycle length is even.
An invariant \(k\)-set, needed for \(j=0\), is then impossible
when \(k\) is odd. When \(k=2\), the all-even cycle types are
a 4-cycle and two transpositions; the former misses \(j=0\)
and the latter misses \(j=1\). This proves necessity of two.
The long \(2k\)-cycle covers \(1,\ldots,k\) by cyclic run
placement, and the identity covers 0, so two always suffice.

All 36 cases with \(2\le n\le12\) were additionally checked by
enumerating cycle types and all \(k\)-subsets. The distinction
comes from the fixed-point-free alternating full complement
constraint at the middle layer, not from the total size of the
comparison grid.
