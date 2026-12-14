# The affine wheel-shear obstruction is sharp even on palindromic gap rows

For every odd prime \(q\), the shortest **palindromic** positive half-gap row which cannot be made admissible at \(q\) by a uniform addition to its gaps has width \(2q-2\), exactly the unrestricted threshold. The witness can be made admissible at every other prime simultaneously. Thus even exact equality of the two derived edge tracks under reflection does not improve the shear threshold.

The guarantee below width \(2q-2\) is the [affine wheel-shear theorem](https://github.com/eliottcassidy2000/math/commit/378683c264fdedf80f9e12728329064b0ebc8ff7), based on the [Brouwer–Schrijver blocking bound](https://ir.cwi.nl/pub/9858/9858D.pdf). The new point is that its minimum blocker can be realized with a positive palindromic difference itinerary, hence with common edge values at every depth.

## A reflected explicit row

Write \(q=2k+1\). Take the following first half of a gap row and then append its reversal:
\[
\underbrace{q,\ldots,q}_{k-1},\quad k+1,\quad
\underbrace{1,\ldots,1}_{k}.
\]
There are \(2k=q-1\) gaps in this first half. Let \(S_i\) be the cumulative half-offsets and \(j=i-(q-1)\) the index centered at the middle point. In the first half, the nonzero centered indices modulo \(q\) run through \(j=1,\ldots,2k\) in that order. The centered middle offset is zero mod \(q\), and the corresponding first-half offsets are
\[
S_i=0\quad (j=1,\ldots,k),\qquad
S_i=j\quad(j=k+1,\ldots,2k)
\quad\bmod q .
\]
Palindromy gives \(S_{2(q-1)-i}=2S_{q-1}-S_i\), which is exactly central reflection \((j,S)\mapsto(-j,-S)\) mod \(q\). Since negation exchanges the two indicated groups of nonzero \(j\)'s, the two halves together give **all** points on the two intersecting lines \(S=0\) and \(S=j\), once each except their common central point. This is a blocker, so for every uniform shift \(c\) the shear \(S_i\mapsto S_i+ic\) hits every residue. Equivalently, the two lines project with slopes \(c\) and \(1+c\), at least one of which is nonzero. At \(q=3\) the witness is the palindrome \((2,1,1,2)\).

No positivity or physical-row hypothesis was lost: the gaps are ordinary positive integers, and reflecting an input row commutes with taking adjacent absolute differences. Thus its two edge driver tracks coincide at every depth. This forces **no** promise about the reset of a particular normalized entrance.

## Isolate the obstruction at one prime

For each symmetric pair of gaps, keep its prescribed residue mod \(q\) and make it divisible by every prime \(\ell\le 2q-1\) other than \(q\), using CRT and then choosing a positive representative. The new row remains palindromic and unchanged in its mod-\(q\) blocking geometry. At every such other prime its offsets are zero and hence miss a residue. Primes above \(2q-1\) are too large to be covered by the \(2q-1\) offsets. For actual prime-offset conventions, doubling the half-offsets makes the \(2\)-part automatically admissible and does not change any odd-prime test. Moreover one may restrict future shears to multiples of the other wheel primes, preserving all those tests; the \(q\)-block is still unsalvageable.

A direct replay tested the displayed positive palindrome through every odd prime up to 151. Archive ingredients: the [physical palindrome prefix embedding](https://github.com/eliottcassidy2000/math/commit/548bd2f8f69438c2a46eb047d400a0aab6ae2186) supplies the distinction between a palindrome and a marked entrance; [the common-sign fold compression](https://github.com/eliottcassidy2000/math/commit/0acf6d869bfd7c6850a2aa842b131e2b531b7950) motivates retaining the same reflection sign on both lines; [A203069's prime collar wheel](a203069-collar-wheel-two-site-coverage.md) motivates isolating the prime at which a finite wheel obstruction occurs. The construction is **not** a prime-tuple occurrence claim; at the obstructing prime no such large tuple is admissible.
