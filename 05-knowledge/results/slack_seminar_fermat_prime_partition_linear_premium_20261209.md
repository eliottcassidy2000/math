# Linear-log Fermat probe premium for balanced sign partitions

Extend [the elementary global sign-block bound](slack_seminar_fermat_sign_block_elementary_growth_20261209.md), [Shannon's strengthened divisor clock](https://app.slack.com/archives/C0CR5PHT4LR/p1796857675177289), and the [exact very-unbalanced product regime](slack_seminar_fermat_factor_specific_probe_product_20261209.md).

Let \(M=2^r\) be the Fermat center, \(r\ge16\), and factor \(F=M^2+1=QR\) with \(1<Q\le R\) and coprime Q,R. Use the quarter-turn slope \(+M\bmod Q,-M\bmod R\). For every nonzero-coordinate probe, write \(K=|xy|/M\).

**Factor-specific bounds.** For the marked slope,
\[
 K\ \ge\ 4r\,Q/M .
\]
Moreover every probe with \(K<4r\) satisfies
\[
 \frac{1+M^{-2}}{K+1}\ \le\ \frac Q M\ \le\ \frac{K}{4r}.
\]
Thus a sign partition with \(Q\asymp M\) costs \(\Omega(r)\) in canonical units, rather than just the global \(\Omega(\sqrt r)\). Conversely, the *only* sign partitions that can realize the square-root scale \(K=O(\sqrt r)\) have smaller factor \(Q\asymp M/\sqrt r\). Very unbalanced factors do not explain near-extremizers either.

## Proof

Use a quarter-turn and simultaneous sign change to arrange \(0<x\le |y|\). Write \(x^2+y^2=j(M^2+1)\). Since \(x^2+y^2\le x^2y^2+1\), necessarily \(K\ge1\) and \(j\le K^2\). All prime divisors of F are \(1\bmod 8r\): 2 has exact order \(4r\), making each prime \(1\bmod8\); the supplementary quadratic reciprocity law then makes 2 a square, so its order divides half of p−1. Hence both Q,R are \(1\bmod8r\), and \(Q\ge8r+1\).

It suffices to consider \(K<4r\) (since \(Q<M\)). A probe on a canonical real line costs at least \(Q^2\), from the two sign-block divisibilities, so that case is excluded. If \(j=1\) away from these lines, then \(|y|\le M-1\) and \(x^2\ge2M\), giving \(K\ge\sqrt M\), impossible because \(4r<\sqrt M\) for the indicated Fermat exponents. Thus \(j\ge2\) and \(|y|\ge M\), so \(1\le x\le K\).

Set \(k=(y+Mx)/R,\ \ell=(y-Mx)/Q\). These are nonzero, and \(k\equiv\ell\bmod 8r\). They cannot coincide: if they were both a signed w, with \(1\le|w|\le K\) from \(w^2=j-x^2\le K^2\), then
\[
 (|y|-|w|)(|y|+|w|)=jM^2 .
\]
One factor is divisible by \(M^2/(2|w|)\) or a larger power of 2, because the two differ by \(2|w|\). Yet \(2|w|(|y|+|w|)\le 2K^2(M+1)<M^2\) for \(K<4r,\ r\ge16\). This is a contradiction.

For unequal quotients, the key is to estimate their difference in the *given sign frame*, rather than via a product bound only:
\[
 \begin{split}
 8r\le |k-\ell|
 &\le |y|(1/Q-1/R)+Mx(1/Q+1/R)\\
 &\le KM(1/Q-1/R)+KM(1/Q+1/R)
  =2KM/Q .
 \end{split}
\]
This proves the right-hand bound on Q/M and the claimed factor-specific lower bound on K. For the other endpoint, \(y+Mx\ne0\) is a multiple of R. Since \(|y|=KM/x\),
\[
 R/M\le |y+Mx|/M\le K/x+x\le K+1
 \quad(1\le x\le K).
\]
The last inequality is convexity, or \((x-1)(x-K)\le0\). Use \(QR=M^2+1\) to obtain the left-hand bound on Q/M.

This is a marked factor-specific constraint, not a claim that such near-balanced factorizations recur or that undecided Fermat numbers are prime or composite.
