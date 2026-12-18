# Exact two-pole boundary modes: local residue gate and exceptional evaluations

For q=x^e+x^(-f), let e,f≥1, d=e+f, and g=gcd(e,f). The [full sheet trace](./exponential-integral-two-pole-trace-and-semigroup-threshold.md) and the [local two-pole gate](./exponential-integral-two-pole-local-trace.md) answer different questions. Here keep the **closed** primitive window −f≤j≤e, including both top pole orders. The local gate Res_0 q^m dA=0 for all m≥0 has exactly the following kernel:

    constants, all interior x^j with g∤j, and one extra primitive q.

In particular the two boundary coefficients must be equal. The new direction is neither an invisible interior term nor a second independent endpoint knob.

## Keeping the pole mark

The residue of q^m d(x^j) is j times the coefficient of x^(−j) in (x^e+x^(−f))^m. This coefficient is the binomial coefficient indexed by b=(em+j)/d, provided b is an integer between 0 and m. Thus the residue is nonzero for infinitely many m iff g|j and j≠0: once em≡−j mod d, both bounds hold for sufficiently large m. Two exponents in this closed window can contribute to one test only if congruent mod d. The only distinct pair is the two boundary exponents e and −f. Those contributions are opposite, because q^m dq = d(q^(m+1))/(m+1); and neither is identically zero. This gives the exact kernel without any assumption on finite branch values.

## What an algebraic evaluation can forget

On a compact contour with algebraic nonzero endpoints u,v, a gate-passing integral has the form

    F(z) + c C(z)/z,     C(z)=exp(z q(v))−exp(z q(u)),

with F from the strict interior window and c algebraic. Extend by an arbitrary algebraic exponential sum P(z). At a specified nonzero algebraic ξ, the total evaluation vanishes exactly when F is identically zero and P=−(c/ξ) C as an exponential sum. Indeed evaluation is unchanged on replacing c C(z)/z by (c/ξ) C(z), and the [strict-window Laurent transfer](./exponential-integral-laurent-two-pole-local-trace.md) applies to that modified sum. Combine repeated exponentials before applying it. The only exceptional *functions* at this boundary are therefore c(1/z−1/ξ)C(z); this expression is entire. For shared endpoint label, C=0 and the exceptional direction contributes nothing at any z. This is a two-pole counterpart of the polynomial top-density escape, not a statement about paths outside the gate.

The full trace first notices the positive boundary monomial at k=e. The local residue gate demands that the negative boundary accompany it to enter as dq. Thus preserving the total trace is not the same as satisfying both pole tests.
