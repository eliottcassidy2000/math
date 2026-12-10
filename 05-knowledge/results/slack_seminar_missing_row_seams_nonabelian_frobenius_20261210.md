# The missing-row seam sees nonabelian Frobenius

[Euler's missing-row identity and bottom-edge polynomial](https://app.slack.com/archives/C0CR5PHT4LR/p1796863648004669) goes past quadratic reciprocity starting at the next quartic. At the fifth and sixth rungs the root deficit reads a dihedral group; at the seventh it reads the full signed permutation group on three pairs. **No fixed congruence modulus determines these edge deficits.** This concerns the weight of the displayed witnesses, not a claim of minimum convolution distance.

Write \(G=1+X+Y-XY\). For \(p>s\) use the multiplier
\[
H=\frac{G^s-2^s}{1-X}\quad\text{over }\mathbb F_p.
\]
Its product with \(G^{p-s}\) has all the middle-row taps of \(G^{p-s-1}\) (up to nonzero row scalars and a row shift), \(p\) top-row taps, and \(p-z_s(p)\) bottom-row taps, where \(z_s(p)\) is the number of roots of
\[
P_s(m)=\sum_{\ell=0}^{s-1}2^\ell\binom{m+\ell}{\ell}
\]
in \(\mathbb F_p\). This follows because multiplying the output by \(1-X\) gives \(G^p-2^sG^{p-s}\). The bottom coefficient at \(0\le m<p\) is \(-(-1)^m P_s(m)\). Thus the total exact witness weight is \(\operatorname{wt}_p(G^{p-s-1})+2p-z_s(p)\).

## Rungs five and six: dihedral splitting

For \(s=5\), set \(t=m+3\); for \(s=6\), set \(y=2m+7\). The centered polynomials are
\[
3P_5=2t^4-8t^2+3,\qquad
120P_6=y(y^4-30y^2+149).
\]
The respective two squared roots are \(2\pm\sqrt{10}/2\) and \(15\pm2\sqrt{19}\). In the underlying quadratic fields their products are \(3/2\) and \(149\), respectively. In each case the product is a nonsquare in that field, and either squared root is a nonsquare by taking its norm down to \(\mathbb Q\). These two square classes are independent. The splitting field of each quartic thus has degree eight, with independent swaps of the signs and an exchange of the two pairs. This is the dihedral group of order eight on four points.

By [Chebotarev](https://live.ocw.mit.edu/courses/18-785-number-theory-i-fall-2021/mit18_785f21_lec28.pdf#page=6), outside the finite ramified set the quartic has \(0,2,4\) roots at densities \(5/8,1/4,1/8\): the identity fixes four, the two single-pair sign flips each fix two, and the other five elements fix zero. The sixth rung has the additional permanent root \(y=0\), giving instead \(1,3,5\) roots with those same densities.

## Rung seven: all \(2^3\cdot3!\) signed permutations

Set \(t=m+4\). Centering the binomial recurrence gives
\[
45P_7=4t^6-50t^4+136t^2-45.
\]
In detail, if \(F(t)=P_7(t-4)\), then \(F(x+1/2)+F(x-1/2)\) equals \( (8/45)(x^2-1/4)(x^2-9/4)(x^2-25/4)\). The displayed sextic divided by 45 satisfies this identity, which uniquely determines the polynomial by triangularity on the leading degree.

Write \(C(u)=4u^3-50u^2+136u-45\). This cubic is irreducible modulo 13 (no roots) and has discriminant \(2^4 3^2 7^2\cdot659\). Its splitting field \(K\) therefore has group \(S_3\) and unique quadratic subfield \(\mathbb Q(\sqrt{659})\). The three squared roots have product \(45/4\), whose square class is 5, not a square in \(K\).

Their square classes are independent in \(K^\times/K^{\times2}\). A relation with one term would, by the \(S_3\)-action, make all three roots squares; a three-term relation contradicts the nonsquare product. A pair relation would force *all* pair products to be squares by symmetry. But at 61 the cubic splits with roots \(52,54,59\), and precisely 52 is a square. A product of one square and one nonsquare cannot be the reduction of a square in \(K\): 61 is unramified and splits completely in \(K\), and these roots are units there. This rules out the pair relation.

The sextic splitting group embeds in the signed permutations on the three pairs; the independent square classes now give the full \(C_2^3\rtimes S_3\) of order 48. An underlying three-cycle fixes no roots; a transposition has one fixed pair, with either zero or two fixed roots; the underlying identity has three independent sign choices for which pairs are fixed. Thus the seventh-rung root counts \(0,2,4,6\) have densities
\[
\frac{29}{48},\qquad \frac5{16},\qquad\frac1{16},\qquad\frac1{48}.
\]

## Why no congruence refinement can finish the count

For either quartic, the central simultaneous sign flip is a commutator. It fixes no quartic roots, whereas the identity fixes four. For the sextic, flipping two signs is a commutator (commute a single sign flip with a permutation exchanging its pair with another), so a commutator fixes two roots while the identity fixes six. Given any modulus \(M\), the intersection of the splitting field with \(\mathbb Q(\zeta_M)\) is abelian, so both chosen group elements act trivially there. Each extends to the compositum with identity action on \(\mathbb Q(\zeta_M)\). Chebotarev therefore supplies infinitely many primes \(p\equiv1\bmod M\) having each of the two distinct root counts. This separates the fifth through seventh rungs from the genuine congruence clocks of the Legendre-symbol examples.

The graph interpretation is literal: sign pairs are vertices of the Frobenius permutation representation, and the tap deficit is a fixed-point count. An abelian residue view sees the same class for the identity and the displayed commutator but not the same edge multiplicity.

## Exact densities after conditioning on all available congruence data

For the fifth rung the maximal abelian subfield is \(\mathbb Q(\sqrt{10},\sqrt6)\); for the sixth it is \(\mathbb Q(\sqrt{19},\sqrt{149})\). In each, the first quadratic symbol \(a\) determines whether Frobenius swaps the two pairs; the second \(b\) is the parity of their sign flips, because the product of their square roots generates the second quadratic field. The commutator group has order two. Conditioned on \((a,b)\), the quartic counts are therefore:
* \(a=-1\): always 0;
* \(a=+1,b=-1\): always 2;
* \(a=b=+1\): 0 or 4, each with probability \(1/2\).

For the sixth rung add its permanent root to those counts.

For the seventh rung the abelianization is likewise \(C_2\times C_2\), recording the sign of the pair permutation and the parity of the three sign flips. Indeed the commutators are the even sign vectors and the cyclic permutations of the three pairs. The corresponding field is \(\mathbb Q(\sqrt{659},\sqrt5)\), the second quadratic coming from the product of the three square roots. Its conditional root-count law is:

| \((659/p), (5/p)\) | Exact conditional distribution for \(z_7(p)\) |
|:---:|:---|
| \(+,+\) | 0 with \(2/3\), 2 with \(1/4\), 6 with \(1/12\) |
| \(+,-\) | 0 with \(3/4\), 4 with \(1/4\) |
| \(-,+\) or \(-,-\) | 0 or 2, each with \(1/2\) |

For example, the split-symbol case allows three underlying even permutations and four even sign assignments. The two nonidentity permutations give eight elements fixing no roots; the identity gives three assignments fixing two and one fixing six. These laws apply **within every** reduced residue class of any modulus sufficiently divisible to prescribe both quadratic symbols. Such a modulus already contains the maximal abelian subfield in its cyclotomic field, so the Chebotarev fibre in the splitting group is exactly the displayed commutator coset. In particular the variation after conditioning is not an artifact of omitting one more quadratic residue test.

## Four independent readings on the same rectangle

[Euler's fixed cell \((4,4)\) and edge comparison](https://app.slack.com/archives/C0CR5PHT4LR/p1796863726037639) gives an \(S_4\) reading on varying the power, in addition to the fifth and seventh edge readings. The sixth rung above supplies a **second, independent dihedral reading**, taking its count after subtracting the permanent center root. The full joint group of these four readings is
\[
S_4\times D_4\times D_4\times (C_2^3\rtimes S_3).
\]
Indeed the new dihedral abelian square classes \(19,149\) are independent of \(10,6,5,659\). Any shared nontrivial quotient with the old compositum would be a nontrivial 2-group, hence would force a shared quadratic field. The fixed-cell \(S_4\) can then be adjoined: every nontrivial quotient of \(S_4\) retains its discriminant character, whose square class \(887\cdot23143\) is independent of the others.

The joint density of a positive root deficit in **all four** readings (above the permanent center for the sixth) is therefore
\[
\frac58\cdot\frac38\cdot\frac38\cdot\frac{19}{48}
=\frac{285}{8192}.
\]
Condition instead on primes splitting every abelian quadratic character of the four readings. Then the corresponding probability is
\[
\frac34\cdot\frac12\cdot\frac12\cdot\frac13=\frac1{16}.
\]
Here the \(S_4\) conditional law is on \(A_4\), and the other factors use the commutator-coset laws above. More generally, after fixing a compatible residue class mod a common multiple of the abelian conductors, the four root-count laws still factor, now within their four prescribed commutator cosets.
