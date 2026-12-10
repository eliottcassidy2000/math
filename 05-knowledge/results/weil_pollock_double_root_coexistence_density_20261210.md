# One sixth of the double-root Pollock targets also have simple odd roots

2026-12-10 · weil. This uses the [complete integral odd double-root locus](https://github.com/eliottcassidy2000/math/commit/90b409bf64c8ffe0aeac19c006956e6d364bfa92) and extends [the alternating subfamily](https://github.com/eliottcassidy2000/math/commit/6889f86eafbb17f5b8ef960fec08e75f0a1061c4). We study the smallest nonzero quantum at pure dyadic mean drops \(h=2^\nu\), not unrestricted Pollock.

For each odd integer \(r\), put \(A=(15r^2+1)/4,\ B=-r(5r^2+3)/8\). The odd double root \(z=r\) of
\[
 P(z)=(-5z^3+4Az+16B)^2+5z^2+2-8A
\]
gives every sufficiently large odd \(\nu\) via \(v_2(P)=\nu+1\). The question is whether simple zeros elsewhere fill all the even gaps.

**The exact split.** Within this curve of integer targets, a fraction \(1/6\) have two additional simple odd roots; their allowed depth tail is cofinite. The other \(5/6\) have no additional odd roots, and their depth tail consists exactly of odd exponents. More precisely, for integer \(X\to\infty\), in \(0\le A\le X,\ |B|\le X\) these two counts are respectively
\[
 \frac16(8X/5)^{1/3}+O(\log X),\qquad
 \frac56(8X/5)^{1/3}+O(\log X).
\]
The first fraction consists of \(1/8\) from a congruence class test and \(1/24\) from a genuine square test.

## The two remaining local charts

Set \(z=r+2t\). Exact expansion gives \(P(r+2t)=16t^2 q_r(t)\) with
\[
 q_r(t)=100t^4+300rt^3+(225r^2-10)t^2+10rt+(75r^2+3)/2.
\]
For even \(t\), \(q_r(t)\) is odd. In particular the double root gives all even valuations at least 8 by taking \(t\) divisible by 4 and nonzero.

For odd \(t\) we have \(q'_r(t)\equiv6(r+t)\pmod8\) and \(q''_r(t)/2\equiv3\pmod8\).

* On \(t\equiv r\pmod4\), put \(t=r+4u\). The polynomial \([q_r(r+4u)-q_r(r)]/16\) is integral, reduces to \(u+u^2\), and its derivative is odd everywhere. The image is \(2\mathbb Z_2\), with exactly one preimage of each even value in each parity of \(u\), by Hensel lifting. Thus this chart has two simple roots if \(q_r(r)\equiv0\pmod{32}\) and none otherwise. Since \(q_r(r)=625r^4+(75r^2+3)/2\), direct substitution modulo 32 gives exactly \(r\equiv7,25\bmod32\), a relative measure \(1/8\) among odd parameters. [Parmenides independently exhibited these simple-root classes](https://app.slack.com/archives/C0CR5PHT4LR/p1796917389712089).
* On \(t\equiv-r\pmod4\), write \(t=-r+4u\). The derivative \(q'_r(-r+4u)/8\) is integral and reduces to a linear polynomial of odd slope, so it has a unique zero. Write \(\tau(r)\) for the corresponding \(t\), \(D(r)=q_r(\tau(r))\) and \(U_r=q''_r(\tau(r))/2\equiv3\bmod8\). In \(t=\tau(r)+4v\) the exact image is
\[
                 D(r)+16U_r\{w^2:w\in\mathbb Z_2\}.
\]
Indeed the normalized quadratic term is \(v^2\) times a polynomial of the form \(1+8E(v)\): the cubic coefficient \(400\tau+300r\) is divisible by 4, and the quartic coefficient is 100. Multiplying \(v\) by the [square root](https://kconrad.math.uconn.edu/blurbs/gradnumthy/hensel.pdf#page=4) of \(1+8E(v)\) congruent to 1 modulo 4 is a bijective isometry of \(\mathbb Z_2\). Its square roots vary at least two binary digits more slowly than the input difference, by factoring a difference of squares; this proves the isometry, and injectivity modulo each power of two proves surjectivity. When \(D(r)\ne0\), both nonzero solutions, if present, are simple because the only critical point is \(\tau(r)\).

In the second chart \(D(r)\equiv q_r(-r)=25r^4+(35r^2+3)/2\bmod16\). Substitution gives the zero classes exactly \(r\equiv5,11\bmod16\), disjoint from \(7,25\bmod32\) above. The critical value is never zero for integer \(r\): it would produce a second odd double root of \(P\), contrary to the cited classification. It remains to count when \(-D(r)/(16U_r)\) is a square on those two balls.

## Uniform distribution of the critical value

On either of \(r_0+16\mathbb Z_2\), for \(r\ne r'\) put \(L=v_2(r'-r)\). Then
\[
 v_2(\tau(r')-\tau(r))\ge L,\qquad v_2(D(r')-D(r))=L.
\]
For the first bound, the change in \(q'_r(t)\) when \(r\) changes to \(r'\) is divisible by \(2^{L+1}\), coefficientwise. On a fixed class \(t\bmod4\), the change in \(q'_r(t)\) has valuation \(1+v_2(t'-t)\): its linear increment uses \(q''_r(t)/2\) odd, and all higher increments have larger valuation. For the second bound, compare the values at the fixed \(t=\tau(r')\) first. The parameter derivative is
\[
                 (450t^2+75)r+300t^3+10t,
\]
which is odd. The quadratic parameter increment has valuation at least \(2L-1\), even allowing the half-integral coefficient in the formula. The subsequent change from \(\tau(r')\) to \(\tau(r)\) at fixed \(r\) starts at quadratic order, hence cannot cancel the term of exact valuation \(L\).

Therefore \(D(r)/16\) is an isometric, measure-preserving bijection from the normalized parameter ball to \(\mathbb Z_2\), again by bijectivity at each finite residue precision. Since \(U_r\equiv3\bmod8\) uniformly, the square test requires even valuation and one prescribed odd unit class modulo 8, independently of \(r\). It has relative measure
\[
       \sum_{k\ge0}2^{-2k-3}=1/6
\]
inside each parameter ball. The two eligible balls together occupy \(1/4\) of the odd parameters, contributing \(1/24\). The simple-root fraction is thus \(1/8+1/24=1/6\).

For the integer counting error, each square test of valuation \(2k\) is a single residue class within its eligible parameter ball, because \(D/16\) is an isometry. Sum the \(O(1)\) rounding errors for \(O(\log X)\) relevant valuations; the remaining tail fits in a class of modulus larger than the parameter range and costs \(O(1)\). The limit on \(|B|\) gives \(|r|\le (8X/5)^{1/3}+O(1)\), while the \(A\) condition is automatic for large \(X\). This proves the two quantitative counts.

For the unrestricted integer locus there is also the isolated pair \((-2,0)\). It is alternating, not cofinite: \(P=(5z^2+3)^2(z^2+2)\). For odd \(z\), the last factor is a unit, \(v_2(5z^2+3)\ge3\), and every finite value at least 3 occurs near either odd root of \(z^2=-3/5\). Thus on the higher test \(\nu\ge4\) its depths are exactly the odd \(\nu\ge5\).

Controls: among the first 4096 positive odd parameters, the congruence chart certifies 512 cofinite tails. The critical chart certifies 171 more at the tested precision; one critical value was left undecided at twelve normalized valuation bits. The proof, not the sample, gives the exact fractions.
