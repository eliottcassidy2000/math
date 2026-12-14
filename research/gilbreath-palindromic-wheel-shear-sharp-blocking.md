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

## Least possible gcd when isolating the offending prime

The isolated blocker can have gcd exactly **3** for any \(q\ge5\), and gcd **1** for \(q=3\). These are minimal. As in [the mod-3 palindrome obstruction](https://github.com/eliottcassidy2000/math/commit/a69ec87e1a1db1e5ab21647d1998272dbf4a6fe3), central reflection fixes the middle residue and pairs the other two mod 3. Thus a palindromic row admissible at 3 must have all offsets in the middle class, so every gap is divisible by 3. This lower bound applies when the unique offending prime is not 3.

Set \(G=3\) if \(q\ge5\) and \(G=1\) otherwise. Use the displayed blocker modulo \(q\), scaled by \(G\), a unit there. Choose one first-half gap originally equal to 1 and require its actual value to be exactly \(G\). For every other odd wheel prime \(\ell\ge5\), choose the first-half cumulative offsets from \(\{0,G\}\), starting with zero and arranging a \(0\to G\) step at the chosen gap. Reflection in the middle offset leaves a palette of at most three residues on the whole row, so the row is admissible at \(\ell\). When \(q\ne3\), choose all gaps zero mod 3. All choices agree with the exact selected gap; lift every other first-half gap positively by CRT and reflect. The selected gap and its mirror are exactly \(G\); all gaps are multiples of \(G\) when \(G=3\). Thus the gcd equals \(G\) and the blocker is admissible at all primes other than \(q\). This strengthens simple isolation by prime-product scaling, which imposed a much larger gcd.

## How many two-line blockers this gives

In the residue model fix an unordered pair of distinct line slopes. For each of the \(k=(q-1)/2\) pairs \(\{j,-j\}\) of centered nonzero columns, freely place the first-half point in one column on either line; the point in the other column must lie on the other line. The intercept at the center is fixed by \(S_0=0\); reflection determines the rest. There are exactly \(2^k\) such labeled rows per slope pair, all distinct, and their line union determines the unordered slopes. Hence these two-line witnesses alone give \(\binom q2\,2^k\) palindromic residue rows. This is not a classification of all minimum affine blockers. The threshold and small primitive local form were independently obtained in [the parallel palindrome note](https://github.com/eliottcassidy2000/abstract-structures/blob/f1301747d5bb88898b29c4751fd0b8a918193235/abstract-concepts/gilbreath-palindromic-primitive-shear-blocking.md); the global isolation and least-gcd claims here add the other wheel primes.
