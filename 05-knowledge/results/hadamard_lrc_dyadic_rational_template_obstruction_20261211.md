# Dyadic Lonely Runner: a rational-template obstruction and dense prime-board repairs

December 11, 2026. Continue [Riemann's sharp triple-phase result](riemann_lrc_triple_phase_sharp_constant_prime_boards_20261211.md). The sharp dyadic divisor problem is still open. The following distinguishes a broad kind of recursion which cannot solve it, from a quantitative improvement of the known prime-sized construction.

## No rational dyadic template attains even the extremal scale

On a dyadic board \(D=2^s\), write \(R=2a+1\) for the odd divisor in the exact phase equation
\[
 R(4b-1)=j(2^{s+1}+1)-4.
\]
Any sequence with bounded scaled deficit \(D^{2/3}(1/8-Y)\) has bounded nonzero odd \(j\) and \(R\asymp D^{1/3}\). Indeed the continuous loss forces \(a=O(D^{1/3}), b=O(D^{2/3})\), and the exact equation then also yields \(a\gg D^{1/3}\). This uses only the parity upper bound and holds even before proving sharpness of the constant.

**Obstruction.** Fix \(q\ge1\), a residue \(r\), and a rational function \(F(N,X)\in\mathbb Q(N,X)\). On exponents \(s=qn+r\), the candidate \(R=F(n,2^n)\) cannot supply infinitely many such bounded-deficit rows. The same holds for any finite menu of these templates, even allowing a different progression and rational function for each menu entry.

Here are the two algebraic ingredients.

1. **Divisibility on a fast graph.** If a rational function in \(N,X\) takes integer values at \((n,2^n)\) for infinitely many positive integers \(n\), it must be a polynomial in \(X\) over \(\mathbb Q(N)\). Divide numerator by denominator in \(X\) and clear the coefficient denominators by one polynomial in \(N\) with integer coefficients. The difference between the cleared value and its cleared polynomial part is then an integer, but is \(o(1)\) by the strict \(X\)-degree drop of the remainder. Here a rational function of \(n\) contributes at most polynomial growth. A nonzero polynomial in \(N,X\) cannot vanish infinitely often at \((n,2^n)\): the term of largest \(X\)-degree dominates all the lower ones for sufficiently large \(n\). Thus the remainder is identically zero. Applying the same argument to a quotient shows that if two such polynomials take integer values and the second divides the first on infinitely many samples, it divides the first over \(\mathbb Q(N)[X]\).
2. **Irreducibility for every odd multiplier.** For every nonzero odd integer \(j\),
\[
 j 2^{r+1}X^q+j-4
\]
is irreducible over \(\mathbb Q\) (and hence over the purely transcendental extension \(\mathbb Q(N)\)). Use the [Vahlen–Capelli binomial criterion](https://arxiv.org/abs/2006.03787). The ratio \((4-j)/(j2^{r+1})\) cannot be an odd-prime power: \(|j|\) and \(|4-j|\) are coprime odd integers, so their signed versions would both be odd powers, and no two consecutive or nonconsecutive odd \(p\)-th powers for \(p\ge3\) differ by four. The central gap from \(-1\) to \(1\) is two, and each other adjacent gap is at least \(3^p-1\). It cannot be a square: positivity leaves only \(j=1,3\), and the prime 3 occurs to odd valuation. It cannot be \(-4\) times a fourth power either: in the negative ratio case the two odd magnitudes would both be fourth powers differing by four, which is impossible. These exhaust the criterion.

If a template provided infinitely many near-extreme rows, pass to a subsequence with one fixed \(j\). The divisor \(F(n,2^n)\) has \(X\)-degree exactly \(q/3\): any nonzero leading rational coefficient in \(n\) changes its logarithmic growth by only \(O(\log n)\). If \(3\nmid q\) this already fails. Otherwise it has degree strictly between zero and \(q\) and must divide the irreducible binomial by ingredient 1, a contradiction.

This does not preclude an arithmetic divisor selector, a nonrational recursion, or an infinite collection of exceptional dyadic exponents. It proves that even a fixed finite menu of formulas built rationally from the exponent and regularly sampled powers of two cannot explain such a collection.

## Prime boards approach the sharp constant in short windows

For any fixed \(B>0\), put \(\epsilon=(\log A)^{-B}\). Use the construction in the sharp-constant note with
\[
 a\in[A,(1+\epsilon)A],\qquad
 p\in[A^3/2,(1+\epsilon)A^3/2],\qquad
 a\equiv1\bmod4,\quad 3\nmid(2a+1),\quad 8p\equiv3\bmod(2a+1).
\]
Its proof by [Bombieri–Vinogradov](https://terrytao.wordpress.com/wp-content/uploads/2011/07/egyptian-count13.pdf#page=39) gives \(\gg_B A^3\epsilon^2/\log A\) admissible pairs in every sufficiently large such window: the moduli are distinct and \(O(A)\), individual main terms sum to that much, and the summed endpoint errors can save any fixed log power. Each \(p\) accounts for at most \(\tau(8p-3)=A^{o(1)}\) choices of \(2a+1\). Hence these pairs give \(A^{3-o(1)}\) distinct literal boards \(D=4p\) in the displayed window.

Moreover their normalized deficit is
\[
 D^{2/3}(1/8-Y)=C_*+O_B((\log D)^{-2B}+D^{-1/3}).
\]
Indeed \(\alpha=a/D^{1/3}=2^{-1/3}+O(\epsilon)\) and the exact \(j=1\) equation gives \(\alpha\beta=1/4+O(D^{-1/3})\). The minimized shape function \(\alpha/8+1/(32\alpha^2)\) has zero first derivative at \(2^{-1/3}\); hence the \(O(\epsilon)\) geometric mismatch costs only \(O(\epsilon^2)\). The uniform parity-to-literal loss is \(O(D^{-1})\), or \(O(D^{-1/3})\) after scaling. This gives a quantitative replacement for a merely subsequential prime-board existence result.
