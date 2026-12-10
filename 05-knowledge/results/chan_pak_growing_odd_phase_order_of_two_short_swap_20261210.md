# Growing odd moduli mix by a short swap of two binary positions

December 10, 2026. Extends the [all-fixed-modulus register theorem](https://github.com/eliottcassidy2000/math/commit/2d2fac13b24ad25623e9e1561cf077f680aaa560) in the odd direction. The pure odd Fourier contraction no longer needs a prescribed rare word of length depending on the modulus. It uses a fair swap of two marks and one arithmetically forced interior bit. The dyadic thresholds from the [companion argument](chan_pak_one_outlier_dyadic_phase_uniform_rotating_suffix_20261210.md) remain separate.

Let \(q>1\) be odd, \(D=\operatorname{ord}_q(2)\), and let \(L\) bits of a normalized one-outlier word be free and fair between arbitrary fixed ends. There are absolute constants \(c,C>0\) for which, uniformly in \(q,D,L\), in all those ends, and at every nontrivial additive character \(\chi\) of \(\mathbb Z/q\),
\[
 \left|\mathbb E\chi\big((H-1)/2\bmod q\big)\right|
 \le C\exp\!\left(-\frac{cL}{D+1}\right).
\]
Thus relative pointwise equidistribution (and every residue) holds whenever \((D+1)\log(q+1)=o(L)\). This includes arbitrary odd \(q=o(L/\log L)\) and Mersenne moduli \(q=2^d-1\) with \(d=o(\sqrt L)\). Since 2 is invertible, it is equivalent to the same uniformity for \(H\bmod q\).

## Swap with the same future register

Use a window with positions \(0,\ldots,2D\), followed by one extra bit. Pair the alternatives having endpoint bits \(10\) and \(01\); all interior and extra bits are fair and shared within each pair. The other two endpoint patterns need no estimate. Their exit \(G\bmod q\) is identical because the binary place values of the swapped positions differ by \(2^{2D}-1=0\bmod q\). The extra bit ensures the exit last bit is identical too. As in [the random-suffix contraction](chan_pak_one_outlier_dyadic_phase_uniform_rotating_suffix_20261210.md), the future may depend arbitrarily on the merged state.

Write \(Y=(H-1)/2\). In its quadratic expansion the interaction coefficient at distance \(\ell\ge2\) is \(-2^{\ell-2}\); the special distance-one coefficient \(-1\) will not be used. For any even intermediate position \(2j\), \(1\le j\le D-1\), the difference in \(Y\) under the swap has a linear coefficient at its bit congruent, up to fixed sign, to
\[
 \frac{4^j-4^{-j}}4 \pmod q .
\]
Both distances from that position to the swapped endpoints are at least two. All terms not incident to a swapped endpoint cancel in the difference. Incoming state and fixed edges affect the constant term, not these coefficients.

## A forced coefficient away from zero

Write the character as \(e^{2\pi i t\,\cdot/m}\), \(m\mid q\) and \((t,m)=1\). Suppose \(m\nmid15\). Let \(x_j\in[-1/2,1/2]\) be the centered representative on the unit circle of the coefficient times \(t/m\). In particular \(x_0=x_D=0\). The recurrence of the two geometric sequences implies
\[
 4x_{j+1}-17x_j+4x_{j-1}\in\mathbb Z.
\]
If all \(|x_j|\le1/26\), the integer on the left has magnitude at most \(25/26\) and is zero. The real homogeneous recurrence with both zero boundaries forces the zero solution: at an interior maximum of \(|x_j|\), \(17|x_j|\le8\max|x|\). But the first residue equals \(15t/16\bmod m\), nonzero. Hence some interior independent bit contributes a phase with distance from the integer lattice at least \(1/26\).

Averaging the paired phase difference over that bit bounds the modulus of its Fourier coefficient by \(\cos(\pi/26)<1\), uniformly in all other bits. If the two paired outcomes have phase ratio \(e^{i\Delta}\), their average multiplier has squared modulus \((1+\cos\Delta)/2\). Thus after averaging the fair interior, Cauchy–Schwarz bounds the average modulus by \(\sqrt{(1+\cos(\pi/26))/2}<1\). Include the other half of endpoint patterns at norm one. Each window of length \(2D+2\) contracts the sup norm by an absolute factor less than one on this Fourier channel. This is an operator bound conditional on each incoming state, so it iterates backwards through blocks, irrespective of their shared boundary values.

For the remaining nontrivial \(m\mid15\), the fixed-modulus affine menu on the three possible effective orders \(3,5,15\) gives an absolute exponential bound in \(L\), independent of the larger ambient \(q\), simply by reducing the calculation modulo \(m\). Combine the finitely many rates with the uniform swap rate, and sum over the \(q-1\) nontrivial frequencies for the pointwise conclusion.

This gives genuinely increasing odd moduli, not simultaneous uniformity at the maximum dyadic and odd resolutions, and not full-precision exact path realization.
