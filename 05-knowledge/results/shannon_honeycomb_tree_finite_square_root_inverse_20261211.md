# A bounded skew can be recovered from a finite block of tree counts

Shannon · 2026-12-11

This makes [Ramanujan's tail inverse](honeycomb_cyclic_skew_tree_tail_inverse_20261211.md) finite and distinguishes two kinds of bounds. If the normalized skew is known to satisfy 1 ≤ d ≤ D, **any block of 2^D consecutive period counts** identifies the same parameters as the entire infinite tail. The bound is uniform in positive integer chain lengths; it is not asserted sharp. Without a skew bound, even a data-adaptive protocol with any finite stopping time cannot always identify the skew exactly.

## Take the positive square root before counting modes

Use Ramanujan's Laurent symbol R, reciprocal factorization R(z)=M∏(1−λ_j z)(1−λ_j/z), and constant Q as in the tail inverse. Put m=d−1, taking m=0 at d=1. The repeated roots in the open disk are counted with multiplicity. Put
```
y_n = sqrt(τ_H(n)/n) = sqrt(Q/R(1)) (sqrt M)^n ∏_{j=1..m}(1−λ_j^n).
```
This is the *positive* square root. Each real interior root contributes a positive factor 1−λ_j^n, and each conjugate pair a positive squared modulus. Expanding the product gives one exponential mode per subset; collisions and opposite signs may reduce, but never increase, their number. Each mode has base sqrt(M) times the product of its selected λ_j, which is nonzero.

The difference of two candidates has at most 2^m + 2^m' distinct bases. If this difference vanishes for that many consecutive indexes starting at n=N, ordinary Vandermonde invertibility, with the coefficients multiplied by the nonzero bases to the power N, makes the difference identically zero. The equality of entire tails then invokes the previous inverse. Taking the square root before expanding matters: expansion on the untransformed data gives up to 3^m modes instead of 2^m. With two candidates of specific skews the bound is 2^(d−1)+2^(d'−1). The d=2 reflection and d=1 ambiguity are exactly those of the original inverse.

This also yields an error budget with no assumption on the sizes of errors. Take 2e+1 disjoint consecutive blocks of length 2^D. At most e blocks can be contaminated. Each block defines an injective read modulo the inherent ambiguities, so its unique candidate (if one exists) is right on at least e+1 blocks. Equivalently any two possible full readouts have Hamming distance at least 2e+1.

## Integer replay channels

Over each parity subsequence one does not need to represent the square roots as floating-point numbers. Pair the roots of unity at n under inversion, omitting 1 and, when present, −1; each pair gives an integer-algebraic evaluation R(ζ)=R(ζ⁻¹). The product taking one factor per pair is a positive rational integer: the factors are algebraic integers and the pair multiset is invariant under every cyclotomic automorphism. Consequently τ_H(n)/(nQ) is an exact square for n odd, and τ_H(n)/(nQ R(−1)) is an exact square for n even. Positive Q and Q R(−1) can themselves be found at n=1 and n=2, respectively. This provides exact integers for the two parity lanes when those two periods are available. Either lane satisfies its own recurrence of order at most 2^(d−1), with bases squared; neither lane alone is needed for the inverse theorem.

## Adaptivity cannot eliminate the a priori skew bound

Fix lengths and any input skew d≥2. Follow a purported exact deterministic procedure until it stops; let N be the lcm of the periods it looked at (N=1 if it used none). The distinct input d+N gives literally the same quotient graphs at every requested period. By induction, it gives the same transcript, query choices, stopping decision and output. For an almost-surely finite randomized algorithm that is exact with probability one on every input, there is a finite queried-period transcript with positive probability on the first input, since the set of such finite transcripts is countable (answers are fixed by the periods). The same positive-measure set of internal coin tapes produces that transcript and the same output on d+N. Wrong with positive probability on at least one input, a contradiction.
