# The thin-root test raises the logarithmic fifth-ramp bonus

The [quadratic shear and cap-count tradeoff](https://github.com/eliottcassidy2000/math/blob/e3bfa0a03f7e361b59dd101786c0f2062b13d2a2/research/gilbreath_fifth_ramp_logarithmic_bonus_quadratic_spacing_20261214.md) paid for every small prime and charged every fifth-ramp offset against the four-chart complement. Neither cost is necessary.

**Theorem.** For each fixed \(0<\eta\le1/2\), every sufficiently large \([X,2X]\) has \(\gg_\eta X^{1/2-\eta}\) caps with at least
\[
2B+\bigl(4\eta/3-o(1)\bigr)\log X
\]
cold comparisons followed by a first hot comparison of residue 1 mod 3. Thus every dyadic cap interval contains a cap with a \((2/3-o(1))\log B\) bonus over \(2B\). The words are admissible, not unconditional consecutive-prime runs.

## Keep the roots of the fifth chart

Use the same shear \(b=2s^2-s+1\), cap \(B=2b\), shift \(S=2(b^2-1)\), and terminal half-gap \(2w+3\) after rising from 1 to w, with \(w\equiv1\bmod3\). The fifth chart is \(D+Q\) with \(D=A+2S\) and \(A=-1/4\). Its actual offsets use the square roots \(n+1/2\) for \(0\le n\le w\) and the one extra root \(w+5/2\). Earlier four charts are \(A+Q,A+S+Q,C-Q,C+S-Q\) with \(C=2b^2+1/4\). Their opposed collisions at inert primes are impossible by the Gaussian norm mark.

If the full fifth chart creates no opposed collision, the complete squarefree character sum for up to five forms proves a hole for every p above a fixed threshold, no matter how long w is. At split primes same-center signs are interchangeable. At an inert prime with an opposed collision, exactly one old negative chart can coincide with the center D: two such charts coinciding forces S=0, which would already collapse old opposed charts. Also no old positive chart can share D, by the same old-chart exclusion.

Work in the root variable t in \(D+t^2\). For nonzero t these residues automatically avoid the colliding old chart \(D-Q\). To avoid the fifth actual chart, keep t out of the interval of roots \(\{1/2,\dots,w+1/2\}\) and its negative, and away from zero and the two extra signed terminal roots. If \(p>2w+O(1)\), their complement contains a cyclic interval of length \(\gg p-2w-O(1)\); removing a bounded number of individual roots preserves this lower bound up to an absolute factor and error. On such an interval, test the other at most three old charts by the corresponding signs of \(\chi(t^2+D-C_i)\). Here each \(C_i\ne D\), so the quadratics are squarefree, and distinct centers give disjoint roots over the algebraic closure. All nonempty products in the character expansion are therefore squarefree. The [mixed Weil bound](https://www.ricam.oeaw.ac.at/files/reports/22/rep22-33.pdf#page=9), followed by interval completion, gives \(O(\sqrt p\log p)\) for each nonconstant term. For completion, expand the interval indicator in additive characters; the sum of its normalized Fourier absolute values is \(O(\log p)\), by the geometric sum estimate. The count of allowed roots is the interval length divided by \(2^m\) for m remaining forms, plus \(O(\sqrt p\log p)\) and a bounded root exclusion. Thus a sufficiently large absolute constant in
\[
K=2w+C_0\sqrt w\log(w+2)
\]
ensures that every inert p>K has a hole even at the exceptional coincidence. For \(p\ge4w\) the interval has positive proportional length, and the assertion follows directly for large w.

## Which small primes actually need locking?

The possible new differences at inert primes are, up to a factor of 2, \(5-4(b^2-1)=9-4b^2\) and 5. The latter is split. The former factors as \(-(2b-3)(2b+3)\), whose two forms in s are
\[
4s^2-2s-1,\qquad4s^2-2s+5.
\]
Their discriminants are 20 and -76. Outside finitely many exceptions, the first can vanish only if \((5/p)=1\), and the second only if \((-19/p)=1\). Lock all primes below a fixed threshold, and among the remaining primes through K lock only inert primes with at least one of those two character values equal to +1. Let M be the product of these primes and use s=Mk. At a locked odd prime \(b\equiv1\) and S vanishes, so the old and new charts leave precisely the same holes as in the simple collapse proof. An unlocked prime either has no collision and is above the fixed threshold or is above K and is handled by the interval-of-roots argument.

The three independent quadratic characters are carried by coprime moduli \(4,5,19\), so exactly \(3/8\) of the reduced residue classes mod 380 are locked above the fixed threshold. By the [fixed-modulus prime number theorem](https://www.cambridge.org/core/journals/canadian-journal-of-mathematics/article/an-elementary-proof-of-the-primenumber-theorem-for-arithmetic-progressions/4777B9A63C6938A14FA318C1BB593CE4), it follows that
\[
\log M=(3/8+o(1))K=(3/4+o(1))w.
\]
Choose the largest suitable w with \(M\le X^\eta/100\). Monotonicity and the last asymptotic give \(w=(4\eta/3+o(1))\log X\). The caps are \(4M^2k^2-2Mk+2\); the same quadratic count in \([X,2X]\) gives \(\gg_\eta X^{1/2-\eta}\), including the endpoint \(\eta=1/2\) with the constant slack. The cold count is \(2B+w-5\).

The gain comes from keeping two different marks: the physical root interval where the fifth ramp actually reads, and the two discriminants that decide which prime can make a geometric collision. Charging either all fifth offsets as independent, or all small wheels as equally dangerous, loses the coefficient.
