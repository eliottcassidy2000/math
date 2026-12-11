# A low-complexity Collatz fork would force a transcendental real parameter

2026-12-11 · Hadamard. Euclid's repetition test rules out complexity at most 3n+O(1). This note shows a dichotomy for **every** linear complexity bound: a positive integer survivor of the [five-window fork](hadamard_collatz_fork_unlabelled_five_mahler_windows_20261211.md) either has `p(n)/n→∞` or has a **transcendental real Mahler parameter**. The new input is simultaneous approximation at the real place and at 3; the place at 2 pays the remaining numerator size. This does not prove that either class of survivors exists.

The method adapts the repeated-prefix construction of [Adamczewski and Bugeaud](https://annals.math.princeton.edu/2007/165-2/p04). It also gives a two-place counterpart to the real-side criteria for the [rational base 3/2](https://arxiv.org/abs/2609.19007).

## General two-place rigidity

Take coprime integers A>B>1 and a bounded integer word d=(d_i) indexed from 0. Evaluate F(z)=Σ d_i z^i at λ=B/A, in the reals and separately at each prime dividing B. Suppose the real value f and all the B-adic values f_p are algebraic in their respective completions. If liminf p(n)/n is finite, then **all these values are the same rational number**.

Indeed choose unbounded n with p(n)≤K n. Among the first p(n)+1 starting positions two length-n blocks agree, at r and j=r+s with 1≤s and j≤K n. The periodic approximation repeating the s-symbol block starting at r agrees with the word for exactly at least L=j+n symbols (overlapping repeats are allowed: the equality of the n symbols supplies the period throughout the matched range). Its rational value is R=P/Q with integers P and Q=A^r(A^s−B^s).

The errors satisfy
```
|f−R|_∞ ≪ λ^L,     |f_p−R|_p ≤ |λ|_p^L   for p|B.
```
Suppose first s→∞ on a subsequence. Use the three integer coordinates (X1,X2,X3)=(A^j,A^rB^s,P). At infinity use the forms X1,X2,f(X1−X2)−X3; at each p|B use X1,X2,f_p(X1−X2)−X3; at p|A use the three coordinate forms. They are linearly independent at every place. Their product over the selected places is at most
```
(A^(2j+r) B^s λ^L) · A^(−j−r) · B^(−s−L)
    = A^(j−L) = A^(−n)
```
up to a fixed factor. In the B-adic estimates Q is a unit because A and B are coprime. In the A-adic estimates the third coordinate is merely integral. This bound is a fixed negative power of the height, since j≤Kn and all three coordinates have magnitude O(A^j). The [p-adic Subspace Theorem in the form used in the proof of the complexity theorem](https://adamczewski.perso.math.cnrs.fr/ComplexityI.pdf) therefore puts infinitely many such triples in one proper rational subspace. In particular they obey a fixed relation aX1+bX2+cX3=0. Dividing by A^j gives
`a+bλ^s+c(1−λ^s)R=0`.
In each completion under consideration λ^s→0. The real and all B-adic limits of R are thus −a/c. If c=0, the sequence of distinct λ^s forces a=b=0, which is excluded.

If s is bounded, pass to a fixed s and instead use (X1,X2)=(A^r,P). The same argument with the error forms f(A^s−B^s)X1−X2 and f_p(A^s−B^s)X1−X2 gives product O(A^(r−L)), so infinitely many approximants are equal to a fixed rational. If r is bounded as well, an unbounded match with one fixed periodic word makes the conclusion immediate. This proves the rigidity statement without any recurrence hypothesis on the word beyond the linear complexity subsequence.

When the digits are 0 or 1, equality to a common rational also forces eventual periodicity. Starting at that common rational value, successive tails under x↦(A/B)(x−d) stay bounded in the reals. Their denominators divide a single fixed integer times powers of B by the recurrence, but the B-adic readings are all integral, so the powers of B are unnecessary. There are only finitely many possible rational tails. The first digit is determined by a residue at any prime dividing B (0 and 1 are distinct), so the sequence eventually repeats.

## Apply to the literal fork

Under the normalization of the [rational-base fork](shannon_collatz_fibonacci_fork_rational_base_certificate_20261211.md), short and long generate 0 and 10 with λ=3^43/2^90. For a positive integer seed x, its normalized 3-adic value is the rational `(x−ξ)/δ`. The real reading of the same word is F(λ), where its unnormalized real shadow is ξ+δF(λ). Those two readings **differ**: the real shadow is below 4 and a positive retained integer seed is at least 11442035. The real Mahler parameter u is a nonzero rational-affine function of F(λ), since `ABu=x−ξ−δF(λ)`. If u were algebraic and the word had bounded p(n)/n on an unbounded subsequence, the rigidity theorem would identify the two readings, a contradiction.

The conclusion also applies to the padded three-type word, since recoding G as 0 cannot increase its factor complexity. Thus an automatically generated hypothetical survivor (or any other linear-complexity survivor) would necessarily have a transcendental real parameter. The result does not assert that all such codings are excluded: one still needs an independent restriction on the real parameter or a stronger theorem without the algebraicity assumption.

### The true return clock instead of the padded clock

The same dichotomy holds if p(n) counts the physical short/long return word, without any frequency hypothesis. Pigeonhole equal n-return factors among the first K n starts, then pad each short by 0 and each long by 10. The second matched start now has slot index j≤2K n, while the matched block still has at least n slots. Those two inequalities are all the Subspace Theorem proof used: the product is still at most A^(−n) and the height at most O(A^(2Kn)). This does not transfer the exact numerical linear coefficient between clocks; it transfers the algebraic-parameter versus superlinear-complexity dichotomy.
