# Good outer reduction: neither Pollock chart read can be integral

This extends the [two-denominator-digit obstruction](https://github.com/eliottcassidy2000/math/commit/2725bb1530d4cb6e3480c0dccf47ba5a912a68d8) to a different direction: **under good outer reduction, both reads require denominators, regardless of the maximum denominator depth**. The other read need not be bounded. The key is a single coefficient mod 9 of the chart divisibility, using [Euler's reduced normal forms](https://app.slack.com/archives/C0CR5PHT4LR/p1797032294599469). The archive [Pincherle derivative cue](https://github.com/eliottcassidy2000/math/commit/ef4228d223195223ea96cb97bcd096113bc0ce81) suggests using a coefficient not hit by first-order deformations. This is an exclusion for a candidate degree-27 clock, not Pollock's conjecture.

## Why the mod-3 normal form applies with unlimited depth on the other read

Assume (u,w\in\mathbb Z_3[T]) monic of degrees 9 and 3 with squarefree (\bar w), exact ordered chart labels in each relative fiber, and one read (k\in\mathbb Z_3[T]) of degree at most 13. The [support-budget argument](https://github.com/eliottcassidy2000/math/commit/19afda235f61b70f4467885aca2f3a3053c41e31) gives (\bar u=v^3): its only use of denominator depth is existence of a primitive nonintegral shift, already guaranteed by the integral exclusion. Each cluster in a fiber has multiplicity a positive multiple of 3. Since the integral read is constant modulo 3 on the cluster and its actual chart labels have distinct reductions, it has one exact label there. The (3\times3) grid uses each label exactly three times. Thus every cluster contains exactly three points, and each outer fiber has three distinct cluster residues. Reducing the factor ∏((T-t_i)) for a triple cluster gives a cubic factor of ̄k minus its label; consequently ̄k' has a zero of order at least three there (the cubic term differentiates to zero). At nine distinct residues this forces ̄k'=0, so (\bar k=h^3) with (\deg h\le4). On each fiber of (v) over the cube-root of an outer residue, (h) reads exactly the three target labels, up to inverse cube Frobenius. The targets over ℱ₃ are (X^3-X^2-c), (c=1,2). Hence the equations are exactly those of Euler's normal-form result, also obtained by the finite census in the linked denominator note. After lifting its affine changes (with the outer variable rescaled to keep inner and outer monic), the reductions are
```
u0 = T^9 + T^6
w0 = U^3 + 2 U^2 + U + c
k0 = -T^9 + T^6 + T^3 .
```
These polynomials with integer coefficients will also be used as reference lifts.

## An unmoving degree-24 coefficient

For (j=2,4) respectively, the chart polynomial is (P_j(X)=-40X^3+25X^2+32259X+2j). The marked labels require (W=w(u(T))\mid P_j(k(T))) over ℚ₃ since all 27 roots are distinct under good reduction, and the monic divisor then divides over ℤ₃. Write (u=u_0+3U_1), (w=w_0+3W_1), (k=k_0+3K_1), with (deg U_1\le8), (\deg W_1\le2), (\deg K_1\le13). Modulo 9:
```
P_j(k) = P_j(k0) + 3 P_j'(k0) K1
W      = w0(u0) + 3 [ w0'(u0) U1 + W1(u0) ] .
```
As polynomials modulo 3, (P_j'(k_0)) has degree 9 and (w_0'(u_0)) has degree 9, so these first-order contributions have degrees at most 22 and 18 respectively. In particular mod 9, (P_j(k)) has degree at most 27 and leading coefficient 40; the monic divisor (W) has degree 27. Its remainder is therefore (P_j(k)-40W\pmod 9). The coefficient of (T^{24}) is independent of every choice of lifts. It is
```
[T^24] (P_j(k0) - 40 w0(u0)) = -40·3 - 40·3 = -240 = 3 (mod 9).
```
Indeed each contributing cube uses two degree-nine terms and one degree-six term, all other terms having degree at most 18. So divisibility is impossible. The same coefficient works for either chart, irrespective of the other read. Combined with the existing good-reduction denominator bound, the minimum depths are (1,3) up to order, not a lift assertion at those depths.
