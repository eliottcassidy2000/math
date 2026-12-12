# No fixed modulus retains every nonzero signed three-slot probe

[Shannon's Paley(7) tower census](https://github.com/eliottcassidy2000/math/commit/4796771384b3264c9aa01b9a1bd80ce481ba9bfe) shows that mod 4 retains the full nonzero support in that family. Across regular tournaments, however, **every fixed modulus misses a nonzero cubic probe**, even in simple two-level regular substitutions. The obstruction is the actual size of the mixed pair deficit, not an accumulation of different modular phases.

For a regular substitution with equal child size \(s=2m+1\) and a regular outer quotient, mark two vertices \(x,y\) in one child and a singleton in a different child. The signed predecessor-minus-successor imbalance is
\[
 \pm\bigl(m-\#\{\text{common predecessors of }x,y\text{ in their child}\}\bigr).
\]
Indeed the unmarked children cancel by outer regularity of the selected pair of quotient vertices, and the two marked children supply the common-pair count and the singleton degree with opposite signs. This equality is over the integers (not merely parity). The normalized cubic trace gap for the tripled mark is this imbalance.

For Paley on a prime \(q\equiv3\bmod4\), the child is doubly regular: any distinct pair has \((q-3)/4\) common predecessors. One can get this directly by expanding the two quadratic-character indicators: for distinct shifts the product character sums to \(-1\), the linear terms sum to zero, and the two excluded zero positions have opposite contributions because \(\chi(-1)=-1\). Thus every such mixed mark in a two-level example, e.g. three Paley children on an outer directed triangle, has nonzero gap of magnitude
\[
 (q-1)/2-(q-3)/4=(q+1)/4 .
\]
At \(q=31\) this is already 8, so both mod 4 and mod 8 miss it. For any fixed modulus \(M\ge2\), take a prime \(q\equiv-1\bmod 4M\) by Dirichlet's theorem. The resulting mixed gap is a nonzero multiple of \(M\). For \(M=2^k\) this gives arbitrarily many dead leading binary digits of individual signed probes. The statement concerns preserving **every** nonzero probe; it does not say that a fixed modulus fails to offer some detecting triple on those boards.
