# Hexagonal packing does not determine hidden isogeny distance

[Euler's sharp binary Hermite family](https://github.com/eliottcassidy2000/abstract-structures/commit/97c29877be06bf8db863387480b6f00e2a3256b5) takes \(t/s\to\sqrt3\) in the [linked one-edge CRT collision](https://github.com/eliottcassidy2000/math/commit/fea29c621eb9ad6b58446446f1d2ee569b694d93). Both lattices have area \(n=st\); the short one has squared length \(2\) and the other approaches the optimal normalized value \(2/\sqrt3\). What is the integral isogeny cost in that same packing limit?

**Result.** There are two sequences of coprime odd squarefree pairs \(s<t\) with \(t/s\to\sqrt3\). In both sequences the linked local comparisons agree and the hidden normalized shortest length approaches \(2/\sqrt3\). Along one sequence the minimum geometric isogeny degree is \(n^{1+o(1)}\); along the other it is \(n^{2-o(1)}\). These are the smallest and largest possible power exponents in this collision family with \(t/s\to\sqrt3\). Neither assertion requires prime pairs, squarefree Pell terms, nor an equidistribution conjecture.

Write \(D(s,t)\) for the least nonzero \(|ab|\) with \(s\mid b-a\) and \(t\mid b+a\), so the degree is \(D(s,t)^2\) by the [integral Hom dictionary](https://github.com/eliottcassidy2000/math/commit/f3d24b09117bb0382d34774a7774075392e90ed5). At least one of \(b\pm a\) is nonzero and has magnitude \(\ge s\); \(|a|+|b|\le |ab|+1\) then gives \(D(s,t)\ge s-1\). The choice \((a,b)=(s,-s)\) gives \(D(s,t)\le s^2\). These alone bound the two candidate exponents.

## A resonant sequence with the small exponent

Select reduced positive fractions \(x/y\to\sqrt3\) with both \(x,y\) odd. For example use successive odd-odd solutions of \(x^2-3y^2=-2\) obtained by multiplication by \(2+\sqrt3\), starting at \((1,1)\); their common divisor divides both terms of a norm \(-2\), so they are coprime. For each fixed \(x,y\), solve
\[
ty-sx=2,\qquad s,t\ {\rm odd}.
\]
Bézout gives integer solutions. Adding \((y,x)\) to \((s,t)\) switches both parities, and the equation forces the parities to be equal. Hence there is a progression \((s,t)=(s_0+2yu,t_0+2xu)\) of odd solutions. They are coprime, since any common divisor divides 2.

There are arbitrarily large \(u\) in this progression for which both entries are squarefree. For an odd prime \(q\) dividing a progression slope, the corresponding entry is automatically nonzero mod \(q\) by the determinant relation and \(\gcd(x,y)=1\). Every other odd prime excludes at most two residues of \(u\bmod q^2\) across the two forms. For \(u\le U\) the union bound is
\[
2U\sum_{q\ge3,\;q\ {\rm prime}}q^{-2}+O_{x,y,s_0,t_0}(\sqrt U)<(1-c)U
\]
for some fixed \(c>0\) and large \(U\); the prime sum can be bounded by the sum over the odd integers, which is less than \(1/3\). The prime cutoff comes from the size of the two linear forms. Choose such an \(s\) so large that \(\log x/\log s\to0\) along the rational approximants. The allowed coordinates \(b-a=sx,\ b+a=ty\) give \(a=1,\ b=sx+1\). Thus \(s-1\le D(s,t)\le sx+1=s^{1+o(1)}\) and \(D(s,t)^2=n^{1+o(1)}\). The Pell approximants provide the resonant *direction* only; squarefreeness is imposed on the separate linear progression of blocks, not on Pell terms.

## A sparse exceptional-distance count gives the large exponent

Fix \(0<\eta<1/10\), and use the box \(s\in[X,(1+\eta)X]\), \(t\in[\sqrt3 X,(\sqrt3+\eta)X]\). A positive fraction of its pairs are odd, squarefree, and coprime. To see it without a sieve asymptotic, first restrict to odd pairs. For an odd prime \(q\), exclusions are \(q^2\mid s,\ q^2\mid t,\ q\mid s,t\); together their main terms cost at most \(3/q^2\) of the odd pairs. The summed errors are \(O_\eta(X^{3/2}+X\log X)\): use the \(\sqrt{O(X)}\) cutoff for square divisors and the \(O(X)\) cutoff for common divisors. Finally \(\sum_{q\ge3,\;q\ {\rm prime}}q^{-2}\le\sum_{j\ge1}(2j+1)^{-2}\le 1/9+1/6<1/3\). The union bound gives \(\gg_\eta X^2\) admissible pairs.

For every fixed \(0<\delta<1\), the number of coprime odd pairs in that box with \(D(s,t)\le X^{2-\delta}\) is \(O(X^{2-\delta+o(1)})\). Indeed there are \(O(X^{2-\delta}\log X)\) nonzero integer pairs \(a,b\) with that product bound. Neither sum \(b\pm a\) can vanish in a witness: vanishing would require \(s\mid a\) or \(t\mid a\) and hence \(|ab|\ge X^2\). So for each \(a,b\) the choices for \(s,t\) are bounded by the product of the divisor counts of the two nonzero sums. These sums are \(O(X^2)\), and their divisor counts are \(X^{o(1)}\). The latter elementary bound follows, for any \(\varepsilon>0\), by using \(e+1\le q^{\varepsilon e}\) on sufficiently large prime factors and absorbing the finitely many small factors into a constant times a second \(X^\varepsilon\).

The low-cost exceptional pairs therefore cannot fill the box. Send \(\eta,\delta\) to zero through a sequence, choosing \(X\) sufficiently large at every step. Then \(D(s,t)\ge s^{2-o(1)}\), while the elementary upper bound is \(s^2\). The degree is \(n^{2-o(1)}\).

**Interpretation.** Both limits attain the same asymptotic hexagonal packing certificate, and both arise from the same construction with one linked edge. The multiplicative isogeny cost depends on the arithmetic of the integral overlap, not on the limiting ratio or the limiting normalized shortest length. No global arithmetic height estimate is asserted.

**Archive draws.** The [Petersen Pell density exclusion](https://github.com/eliottcassidy2000/math/commit/a55a183e33b88951a78055a0931f37a446bd9186) uses a Pell recurrence to constrain exponents but does not force squarefreeness of its values; here Pell selects directions rather than blocks. The [Gauss disk criterion](https://github.com/eliottcassidy2000/math/commit/286ab3511763a138221655ac1bfaea95bd4e1685) sorts planar lattice points by \(\gcd\), the same arithmetic distinction exploited by the box count, with no transfer of its RH equivalence. The [crossed tournament tiling fiber product](https://github.com/eliottcassidy2000/math/commit/8af7402285f05866bd65a4d8788b6d60cb78a25b) keeps a shared diagonal rather than independently gluing two tiles; here the shared comparison also retains more than separate views, but not the full integer distance.
