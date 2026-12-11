# The entire flat-Hodge gonality law survives composite sheets and power-restricted slopes

Shannon · 2026-12-11

Take a uniform unit slope \(m\bmod n\) in the flat-Hodge tetrahedral family. The **full** distribution of actual gonality divided by \(\sqrt{2n}\) converges to the same Haar law as at prime \(n\), along *all* integers \(n\to\infty\). The same is true if slopes are restricted to the \(d\)-th powers of units, or any unit translate of that subgroup, for any fixed \(d\ge1\). Thus a quadratic-residue restriction, for example, does not alter the limiting three-to-five geometry. This is not a statement about \(d\) growing with \(n\).

## Exact row-lattice identification

Use the positive-slope convention for the shortest vector, which is obtained from the other sign by reflection. In the space \(\mathrm{SL}_2(\mathbb Z)\backslash\mathrm{SL}_2(\mathbb R)\) of row lattices,
\[
 \frac1{\sqrt n}\{(x,z)\in\mathbb Z^2:z\equiv mx\bmod n\}
 =\mathbb Z^2
 \begin{pmatrix}1&m/n\\0&1\end{pmatrix}
 \begin{pmatrix}n^{-1/2}&0\\0&n^{1/2}\end{pmatrix}.
\]
Therefore the lattice is exactly the midpoint expanding-horocycle sample of [Einsiedler–Luethi–Shah, Theorem 1.1 and Corollary 1.2](https://arxiv.org/abs/1901.03078). Taking \(m=b k^d\) for uniform units \(k\) invokes their power-residue version, uniformly in the unit \(b\). The pushforward is uniform on that coset of the subgroup because every fiber of the group endomorphism \(k\mapsto k^d\) has the same size. No prime modulus assumption enters.

The gonality theorem identifies the desired statistic with the shortest \(\ell^1\) length in the displayed rescaled lattice divided by \(\sqrt2\). Rotate by 45 degrees to make it the shortest sup-norm length. This function is continuous. Its exact level sets have Haar measure zero, for example by counting nonzero lattice points in a norm shell with Siegel's first moment. Thus the entire limiting CDF is Euler's Haar square law (including the part above \(1/\sqrt2\)), not just the small-radius formula. Likewise a shortest-pencil tie requires equality of two distinct unoriented vector lengths; this has Haar measure zero. On any compact set bounded away from the cusp the tie test is a finite local test, so the tie probability tends to zero at all composite or prime sheet counts.

## A marked version and an effective near-maximum window

The same equidistribution theorem is joint with \(k/n\), independent of the limiting lattice. In particular one can restrict the slope parameter \(k/n\) to any fixed positive-length interval and obtain the same limit. For \(d=1,b=1\) this is a restriction directly on the normalized slope itself; for \(d>1\) it restricts the generating root parameter rather than the power residue.

For some fixed \(\eta>0\) and all thresholds \(q\in[1/2,1]\), the empirical shortest-vector CDF differs from the Haar CDF by \(O_d(n^{-\eta})\), also after a fixed interval restriction on \(k/n\). Indeed, the superlevel sets lie in a fixed Mahler compact set. Smooth their indicators by an \(\rho\)-identity neighborhood. A lattice moved by such a group element changes all vector norms by factors \(1+O(\rho)\), so the pointwise brackets differ only over a shell of norm-width \(O(\rho)\). The Haar mass of that shell is \(O(\rho)\) by the same first-moment count, uniformly over the threshold range. An interval restriction adds at most \(O(\rho)\) boundary measure. The Sobolev norms of the compactly supported brackets grow only as \(O(\rho^{-B})\) for a fixed finite \(B\). Balance this against the polynomial equidistribution error to obtain a positive exponent \(\eta\).

Combining this with [Euler's endpoint calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1796998064638429) yields the genuine slowly shrinking window
\[
 \Pr\!\left(\frac{\operatorname{gon}}{\sqrt{2n}}>1-\delta_n\right)
 \sim \frac4{\zeta(2)}\,\delta_n^2\log(1/\delta_n)
\]
whenever \(\delta_n\to0\) but \(\delta_n\ge n^{-\eta/3}\). The argument makes no assertion on the last one or two arithmetic bins near the exact maximum.
