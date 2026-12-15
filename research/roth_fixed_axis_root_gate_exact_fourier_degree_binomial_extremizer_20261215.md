# Exact root-gate degree for the integral fixed-axis Roth repair

[Gauss’s geometric form](https://github.com/eliottcassidy2000/math/blob/5af08a4372fffb8f0b4922027332e14fd7981f17/research/roth_geometric_repaired_derivative_exact_root_gate_degree_20261215.md) gives a polynomial slope derivative off the roots and a Fourier price for simultaneously including the roots. [Hadamard’s integral Euler-pair recipe](https://github.com/eliottcassidy2000/math/blob/64b9509b2c12a9bf6052423849ad69e2cf607fab/research/roth_euler_pairs_one_integral_no_added_blocker_20261215.md) makes the comparison general, with no additional selector exclusion. This note determines the exact whole-torus cost from a finite list of root moments and classifies its lowest extreme for completely split forms.

At an eligible \(p\), write \(f(t)=F(t,1)\) for the reduced polynomial and \(N=p-1\). Assume \(p\) is large enough that \(N>3d\), where \(d\) is the source degree; the released selector already exceeds this. Let \(S\) be the set of rational unit roots, all simple, and \(r=|S|\). Hadamard’s fixed recipe gives
\[
 D J(a)=B(a)=-\gamma a^b f(a)\quad (f(a)\ne0),\qquad
 D J(a)=a f'(a)\quad(a\in S),
\]
where \(B\) has degree at most \(2d\) and \(\gamma\) is an original-selector unit. In particular \(B\) vanishes on \(S\), so the correction supported on \(S\) has weights \(a f'(a)\), without a change to the admitted read, original caps, or selector.

## Finite degree dictionary

If \(r>0\), put
\[
 s_j=\sum_{a\in S}a^{j+1} f'(a),\qquad
 j_0=\min\{1\le j\le r:s_j\ne0\}.
\]
Then the least degree representing the whole slope function on \(\mathbb F_p^\times\) is **\(N-j_0\)**. In particular it lies between \(N-r\) and \(N-1\). The unique canonical representative has degree less than \(N\); multiplicative character orthogonality gives coefficient \(s_j/N\) at \(t^{N-j}\). The \(r\) equations for the possible \(s_j\) form a Vandermonde applied to the nonzero weights \(a^2 f'(a)\), so at least one of the first \(r\) is nonzero. The lower-degree polynomial \(B\) cannot cancel it. If there are no rational unit roots, the slope polynomial is simply \(B\).

The best possible degree \(N-r\) occurs iff
\[
        a^{2} f'(a)\,g'(a)\quad\text{is constant on }S,\qquad
        g(t)=\prod_{a\in S}(t-a).
\]
Indeed the first \(r-1\) moments vanish exactly when the vector \(a^2 f'(a)\) is proportional to \(1/g'(a)\), by Lagrange interpolation of \(1,t,\ldots,t^{r-2}\). This criterion retains the named root set.

## Completely split rigidity

Suppose \(f\) has degree \(d\) and all \(d\) roots are distinct rational units. Then \(N-d\) is attained **if and only if \(f\) is a binomial** (with its two terms in degrees \(0,d\)).

For necessity, the equality test says \((a f'(a))^2\) is constant on the roots. Choose a nonzero \(c\) and partition them into the plus and minus roots according as \(a f'(a)=c\) or \(-c\). Let \(P_+,P_-\) be their monic root polynomials and \(n_+,n_-\) their degrees. The partial fractions of \(c/(t f(t))\) give
\[
 \frac{c}{t f(t)}
    =\frac{d}{dt}\log\!\left(t^{n_- - n_+}\frac{P_+(t)}{P_-(t)}\right).
\]
Here log derivative means \(R'/R\) of the displayed rational function, not a choice of logarithm. At the roots the residues are \(+1,-1\), and the coefficient at zero is \(n_- - n_+\) from the sum of all finite residues; both sides are proper rational functions. The rational function \(R\) tends to 1 at infinity and has degree \(\max(n_+,n_-)\). If its first nonconstant term there has order \(e\), then \(1\le e\le\max(n_+,n_-)<p\), so \(R'/R\) has order \(e+1\) at infinity. The left side has order \(d+1\). Hence \(e=d\), forcing one of the sign classes empty. Therefore \(a f'(a)\) is one constant at all roots, and \(t f'(t)\) minus that constant is divisible by \(f(t)\). Comparing coefficients, \(p>d\) forces every intermediate coefficient of \(f\) to vanish. Conversely for a split binomial the derivative weights \(a f'(a)\) are constant and the root sums vanish for \(1\le j<d\), not for \(j=d\).

This classifies the smallest possible slope degree *given all roots must be observed*. It does not increase the price at the actual selected nonroot and does not identify the prime-dependent carry constant or a common higher Witt lattice.

Archive routes: [first carry rational jet versus Fermat scalar](https://github.com/eliottcassidy2000/abstract-structures/commit/89c8af4bba3888ad260d219e065756df1c96c128), [weighted marked staircase](https://github.com/eliottcassidy2000/translations/commit/c88b31a98d24f18a5fdb5234680259f8a0c1acf6), [marked Witt inventory](https://github.com/eliottcassidy2000/each-problem/commit/594adfc908b68424e69cac5e9e20a6d0b802b8fc), and [binomial Smith / Paley numerals](https://github.com/eliottcassidy2000/numerology/commit/0c885b6fc4a591ddea1ed670dcbf982c0eb3ae73).
