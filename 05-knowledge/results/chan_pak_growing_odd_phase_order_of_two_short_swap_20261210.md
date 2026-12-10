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

## Simultaneous growing odd factors and linear dyadic precision

The swap can replace the rare low-frequency reset in [the mixed-modulus window proof](https://github.com/eliottcassidy2000/math/commit/423ae76c5e0566d11c90cd8cc0c538b2820503c3). Let \(q\ge3\) be odd and allow it to grow with \(L\), subject to
\[
  (\operatorname{ord}_q(2)+1)\log(q+1)=o(L).
\]
For \(Y=(H-1)/2\bmod 2^{k-1}q\) the joint law is:

- \(o(1)\) in total variation from uniform if \(k\le(1/2-\epsilon)L\);
- uniform with \(1+o(1)\) **relative error at every residue** if \(k\le(1/3-\epsilon)L\).

Both are uniform in any fixed leading and trailing pieces. The odd part can thus be \(o(L/\log L)\) without a restriction on its shape, or \(\exp(o(\sqrt L))\) along Mersenne moduli. Applying the same end-bin argument as in the companion note gives the short-score-interval law, with class share \(1/(2^{k-1}q)\), whenever this condition holds for its free length and the binary precision has the stated pointwise margin.

### Low binary orders: a guarded swap

In a mixed character write its binary order as \(2^r\) (allow \(r=0\)), and its nontrivial effective odd order as \(m\mid q\). Put \(P=D\lceil(r+4)/D\rceil\), where \(D=\operatorname{ord}_q(2)\), and swap the bits at positions 0 and \(S=2P+D\). Follow them by \(r+1\) shared bits. The two alternatives have the same outgoing \(G\bmod q\), and the tail makes their outgoing \(G\) coincide modulo \(2^{r+1}\) as well. The extra binary bit in the state is needed to divide \(H-1\) by 2. The outgoing last bit also coincides.

If \(m\ne3\), use the independent middle bits at \(P+j\), \(1\le j<D\). They are more than \(r+1\) from either swapped site, so their coefficient in the binary phase vanishes. On the odd phase their coefficients are, up to common sign, \((2^j-2^{-j})/4\), because \(P,S\) are multiples of \(D\). The centered representatives satisfy \(2x_{j+1}-5x_j+2x_{j-1}\in\mathbb Z\) and zero endpoints. If all are at most \(1/10\), the integer relation is exactly zero, and the maximum principle (\(5>4\)) forces them all to vanish. But \(x_1\) represents \(3t/8\bmod m\), nonzero for a primitive odd numerator \(t\) and \(m\ne3\).

If \(m=3\), use instead the two positions 1 and 2 from the first swapped site. On the binary side both have the same coefficient, since the nearest two weights equal 1 and the other endpoint is too far to contribute. On the odd side the geometric terms from the two swapped sites cancel modulo 3 at distance 2; at distance 1 the exceptional adjacent coefficient changes the difference by a unit modulo 3. Thus their two full-character phases differ by \(1/3\) or \(2/3\) of a turn, and at least one is at distance at least \(1/6\) from the integers.

In either case the single oscillating bit and the two endpoint alternatives give an absolute-factor contraction exactly as in the pure odd proof. Every nontrivial mixed character with \(m>1\) therefore has modulus at most \(C\exp(-cL/(D+r+1))\). This is a sup-norm operator estimate, so the rest of the word can depend on the common outgoing state. For \(r\le J=128\log_2(q+2)+4\), the number of such frequencies is \(q\,2^{O(J)}=q^{O(1)}\); the sum of their absolute coefficients is \(o(1)\) under the condition. Here \(D\ge\log_2(q+1)\), since \(q\mid 2^D-1\).

### Higher binary orders: absorb odd interactions without losing the full and partial norms

Use the [full and partial binary Fourier blocks](chan_pak_one_outlier_dyadic_phase_uniform_rotating_suffix_20261210.md). In each block pin its edge bits, and provisionally fix both odd summaries \(\sum 2^i b_i\bmod q\) and \(\sum 2^{-i}b_i\bmod q\) of its interior, with positions \(i\) relative to the word. Every odd interaction between any two blocks is then determined by their summaries: once edges are pinned all such distances exceed 1, so the coefficient factors as \(2^{-i}2^j/4\). Odd phases within blocks are arbitrary diagonal multipliers. Estimate each summary assignment using **unnormalized indicators** for its allowed words; these indicators have norm at most one, so the binary Fourier operator-norm bounds remain unchanged. Summing the assignments costs at most \(q^2\) per block. This argument does not assume that the conditioned word readings remain uniform.

For \(J<r\le L/12\), pack \(N=\lfloor (L+h)/(5h)\rfloor\), \(h=r+1\), windows of four full blocks with gaps \(h\). There is no binary interaction between windows. The coefficient bound is at most \([q^8\, 2^{-3(r-1)/2}]^N\); internal binary interactions still have the same Fourier form. Since \(q^8\le2^{(r-1)/16}\), their absolute sum over the at most \(q\,2^{r-1}\) frequencies of that order is exponentially small in \(L\), using \(L<(5N+4)h\). This estimate is stronger than needed for total variation.

For \(r>L/12\), the condition already gives \(\log q=o(\sqrt L)\). In the TV range use two full blocks plus a terminal block with \(s=\min(r-1,L-2h-2)\gg_\epsilon L\) free interior bits. The coefficient bound is \(q^6\,2^{-(r-1+s)/2}\) and the sum of its squares over that order is at most \(q^{13}2^{-s}\). In the pointwise range use three full blocks plus \(s=\min(r-1,L-3h-2)\gg_\epsilon L\) free interior bits. The coefficient bound is \(q^8\,2^{-(r-1)-s/2}\); the absolute sum over that order is at most \(q^9\,2^{-s/2}\). All these bounds are exponentially small. Pure binary characters use the earlier unguarded proof. Parseval and Fourier inversion finish respectively the TV and pointwise assertions.
