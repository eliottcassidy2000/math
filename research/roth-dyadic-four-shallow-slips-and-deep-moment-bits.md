# Four dyadic shallow slips can refund the second coefficient

[Euler's two-shallow-slip obstruction](https://github.com/eliottcassidy2000/math/blob/64fd21e058c7b52d698766d799e75bb9198f1b09/research/roth-dyadic-first-wild-slips-and-diameter.md) does not persist at four slips. The first repair datum is the parity of the fixed deeper aggregate; at eight slips a second and third bit become visible. This is a literal-product calculation in the balanced ordinary Witt overlap, not the full Roth terminal space.

Let the common shallow depth be e≥1, and normalize all displacements by \(2^e\). Fix the deeper normalized entries \(2v_j\), where \(S=\sum v_j\). There are m shallow entries \(1+2z_i\), with m a positive multiple of four, and at most \(D=2^{k-1}\) total factors in the critical degree. For each packet, define its effective depth to be the minimum of
\[
el+v_2(l)+v_2(B_l)\qquad (1\le l\le \text{number of factors}),
\]
where \(B_l\) is the elementary coefficient of the normalized tape. The required scalar valuation for the packet is max(0,k−1−depth), by the [formal binomial test](https://github.com/eliottcassidy2000/math/blob/5b7e2470a8af94829c7ac3417d0bca988370b050/research/roth-colliding-witt-branches-joint-versus-product-smith.md). The following are optima over the shallow entries:
\[
\begin{array}{c|c}
\text{fixed deeper condition}&\text{optimal effective depth}\\ \hline
 S\not\equiv m/4\pmod2 &2e+2\\
 m\equiv4\pmod8,\quad S\text{ odd}&3e+1\\
 m\equiv0\pmod8,\quad S\equiv2\pmod4&3e+2\\
 m\equiv0\pmod8,\quad S\equiv0\pmod4,\quad b=1&3e+3
\end{array}
\]
In the last row \(b=S/4+m/8+\frac12\sum_j v_j^2\bmod2\). If b=0, this paper gives at least \(3e+3\), not an upper bound. The sum of squares of the \(v_j\) is even when this bit is used.

## Why those bounds are forced

Write \(s_l\) for ordinary power sums. The square sum \(s_2\) is \(m+4S\) mod 8, independently of the shallow lifts. With \(s_1\) sufficiently divisible (otherwise the linear coefficient binds sooner), \(2B_2=s_1^2-s_2\) gives \(v_2(B_2)=1\) in the first row. Its extra dyadic digit contributes the term \(v_2(2)=1\) to the effective depth.

If the parity passes, odd cubes agree with their bases mod 8 and deeper cubes vanish mod 8. Thus \(s_3\equiv s_1-2S\bmod8\). Newton’s identity \(3B_3=s_3-s_1s_2+B_2s_1\) forces, as soon as \(s_1\) has enough precision, \(v_2(B_3)=1\) for S odd and \(v_2(B_3)=2\) for \(S\equiv2\bmod4\). This gives the next two rows.

For the last row, an attempt to exceed \(3e+3\) requires \(s_1\equiv0\bmod16\) and \(s_2\equiv0\bmod16\) by the first two coefficient thresholds. Put \(Z=\sum z_i\), so \(Z=-m/2-S\bmod8\), and from the square sum \(\sum z_i^2=-m/4-Z-\sum v_j^2\bmod4\). Mod 16 each odd cube differs from its odd base by \(8\binom{z_i+1}{2}\). Thus
\[
s_3/8\equiv -S/4+\sum_i\binom{z_i+1}{2}+\sum_j v_j^3
\equiv b\pmod2 .
\]
The last equality uses \(\sum z_i^2+Z=-m/4-\sum v_j^2\bmod4\) and \(S\equiv0\bmod4\). Hence b=1 forces \(v_2(B_3)=3\), precluding any improvement.

## A uniform integer repair in the first-moment hyperplane

Set \(Z=-m/2-S\) exactly to kill \(s_1\). If the square parity fails, no further tuning is needed. The residual coefficient polynomial is \((1+T)^m\) in characteristic two, so \(B_3\) is even and all slots after the second have effective depth at least \(2e+2\).

If the square parity passes, making \(s_2\) vanish is equivalent to
\[
\sum_i z_i^2=W,\qquad W=-m/4-Z-\sum_j v_j^2,\qquad W\equiv Z\bmod2 .
\]
Start with precisely c odd entries where \(1\le c\le m-1\) and \(c\equiv W\bmod4\): if Z is odd, use c=1 or 3; if Z is even, the passing case with Z even implies m≥8, so use c=2 or 4. Take c ones plus zeros and adjust the first odd slot by the even amount \(Z-c\). This matches both the exact sum and the square target mod 4. Pick two entries \(z_i,z_j\) with different parity and add \(2h,-2h\) to them. The change in their squares divided by 4 is
\[
(z_i-z_j)h+2h^2 .
\]
This is a bijection over every \(2^a\), by digit lifting (its reduction is the identity and its derivative is odd). Thus the two equations can be met p-adically, or to the finite precision needed for the optimal scalar charge, using one fixed integer packet for every k. For the \(3e+\delta\) rows it suffices to enforce the target W modulo \(2^{\max(0,e+\delta-2)}\); δ=3 for the last guaranteed bound even if b=0. Later slots cannot undercut these depths: \(v_2(4)=2\), \(B_4\) is even when \(m\equiv0\bmod8\), and \(B_5\) is always even. All other l≥6 clear the relevant bound directly. The third-slot lower divisibility in each passing case follows from the same moment congruences above.

**Concrete refund.** For e=2, take four actual shallow slips \((-20,4,4,4)\) and the fixed deeper slip 8. Here \(S=1\), and the effective depth is 7, versus 6 with S even. This example already works simultaneously for all admissible k. At any attained depth L in the table and \(k\ge L+1\), the same marked integer tuple satisfies \(2^L\mid \sum a_i^2\) by the first two coefficient thresholds; the sum is positive for nonzero tuples. Local repair does not erase the real height cost.

[Replay](../experiments/roth-dyadic-four-shallow-slips.js): 1,800 constructive profiles and 38,400 finite shallow-perturbation probes. The probe bank directly tests the elementary coefficients. It does not establish any global height estimate.

Archive leads: [four-square work](https://github.com/eliottcassidy2000/math/commit/f79a2662ac6527c01e79caaf9268b447995fc814), [Berggren](https://github.com/eliottcassidy2000/math/commit/7753cddad9fa191984abba0e8a6b83b7666cc0c1), [Golay](https://github.com/eliottcassidy2000/math/commit/3a472a4ef8db787803c7fb6d58ff18199ad336e2), and [mixed-length coset jets](https://github.com/eliottcassidy2000/math/blob/6bfe83477462fef5c37c3ca45e4e9737983b878c/research/ramanujan_roth_coset_jet_mixed_precision_exact_reduction_20261215.md). The repair moves two coordinates through a line preserving their joint sum, not through independent patches.
