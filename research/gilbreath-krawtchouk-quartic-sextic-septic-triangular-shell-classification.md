# Quartic, sextic and septic shell cancellations on the marked triangular cube

Extend the [cubic Pell-shell classification](https://github.com/eliottcassidy2000/math/blob/408682506e326e6cea2884fe11f1fd203d592d46/research/ramanujan-gilbreath-krawtchouk-chambers-and-triangular-pell-shells.md) to three other degrees. For tournament order n use the same marked tiling cube with dimension m=binom(n−1,2). A degree-r fixed character has zero total exactly on those flip shells j for which the binary Krawtchouk polynomial K_r(j;m) vanishes. We restrict to m≥r.

| Walsh degree | Exact zero shells on triangular m |
| --- | --- |
| 4 | Only m=66 (tournament order 13), at j=30 and 36 |
| 6 | None |
| 7 | Only the reflection middle j=m/2 when m is even; no noncentral zeros |

In particular order 13 is the **only** marked triangular dimension where the cubic and quartic characters both have any blind shells, and the blind sets there are disjoint. This is an exact application of published integral-point classifications, not a new Diophantine solver. The connection to an apex is limited to the same marked Krawtchouk chamber.

## Source reduction and full triangular filter

Put u=m−2j. The coefficient of z^r in (1−z)^j(1+z)^(m−j) is K_r(j;m). Its recurrence is

    (r+1)K_(r+1)=u K_r − (m−r+1)K_(r−1),    K_0=1, K_1=u.

At degree four this gives 24K_4=u^4−(6m−8)u²+3m(m−2). Set v=m−u²−1; the vanishing equation is exactly

    3(v²−1)=2u²(u²−1).

[Stroeker and de Weger's quartic theorem](https://www.cambridge.org/core/journals/proceedings-of-the-edinburgh-mathematical-society/article/on-a-quartic-diophantine-equation/21D18D7B3A9466E6DE7244684FDB68B1) gives |u| in {0,1,2,3,6,91}. Their proof factors over Q(√−5), tracks the ideal class of the primes over 2 and 3, and reduces the resulting square-ideal cases to five quartic Thue equations. It is not enough just to treat the norm factors as integer squares. Substituting the corresponding |v| = 1,1,3,7,29,6761 and taking m≥4 yields m in {8,17,66,1521,15043}. The only member with 8m+1 an odd square is 66, for which u=±6 gives shells 30 and 36.

For degree six, [Stroeker and de Weger's Krawtchouk paper, Theorem 1 and Table 1](https://math.deweger.net/papers/%5B32%5DStdW-Kraw-NAvW%5B1999%5D.pdf#page=2), lists the admissible m≥6 as {9,12,16,25,67,345}. For degree seven their Theorem 2 and Table 2 give {9,14,17,22,1029} for the nonmiddle roots with m≥7. Those lists come from integral points on the corresponding rational elliptic curves in coordinates built from m and u², then retaining the square and parity filters. None of either list is triangular. The residual middle at even m is the usual odd-degree reflection zero. For triangular m it occurs exactly at n≡1 or 2 (mod 4), provided m≥7.

## Exact joint read at order 13 and a general no-shared-zero check

At m=66 the cubic zeros are j=26,33,40. Here are the exact values of the other character on each blind shell:

    j      26     30     33    36     40
    K_3     0   −160      0   160      0
    K_4 −1040      0    528     0  −1040

More generally two consecutive degrees can never both vanish at one j in their common range 0,…,m, because the three-term recurrence would force all the earlier degrees down to K_0=0. In this particular cubic/quartic pair one can see the nonzero values directly: when K_3=0, either u=0, giving K_4=m(m−2)/8, or u²=3m−2, giving K_4=−(m−1)(m−2)/4. This is recovery of a blind shell **by changing the marked character**, not by increasing precision or using an unmarked quotient.

If the companion stencil is a strict increasing tape from the alternating-row construction, the same character zero is a coefficient erasure of its eventual polynomial apex. Degree six has no such erasure at any triangular width regardless of the chamber's other coefficients, **within this Krawtchouk family**. Other signed apex stencils can erase sites even at the same width. No assertion about consecutive-prime realization or the fixed prime-2 wall follows.

## Archive crosswalk

The [Krawtchouk coordinates notebook](https://github.com/eliottcassidy2000/math/blob/4f039623dce15b7c27a0931d7e8bc72a2dc9d3b7/07-reflections/krawtchouk-coordinates-of-tournament-space.md) supplies the cube's shell convention; no equality to Hamilton path counts on the unlabeled tournament is asserted. The [exchangeable-shell card](https://github.com/eliottcassidy2000/abstract-structures/blob/19e0bcf69de84521371160f3aa9b9995b0394fa3/abstract-concepts/exchangeable-spare-marks-and-krawtchouk-capacity.md) is why zeros should be studied before pooling the shells. The [Mondrian Pell-address example](https://github.com/eliottcassidy2000/math/blob/3977c8f92222ad6ce3e3e1100070982e77edeb83/research/mondrian-pell-minimum-gap-all-four-59-adic-addresses.md) distinguishes two signed coordinates at identical norm: here two characters at the same shell have complementary blindness even when one has zero sum. The [dyadic dilation theorem](https://github.com/eliottcassidy2000/math/blob/0ef13fa6d51aaac0f2c97ed92142f3792133c043/research/gilbreath-universal-dyadic-stencil-dilation-and-midpoint-erasure.md) concerns a larger stencil class and must not be inferred from this triangular filter.

## Modular contrast: a two-probe digit test and an exact surviving-shell count

The all-height integral conclusions above were obtained in parallel by [the quartic shell note](https://github.com/eliottcassidy2000/math/blob/378815c3e28be43b37169393d5e0720f3027797c/research/krawtchouk-quartic-triangular-shell-unique-five-blind-slots.md) and [the sextic/septic shell note](https://github.com/eliottcassidy2000/math/blob/783f2322262d19125726f205057606c1c5cee3cf/research/krawtchouk-triangular-shell-six-seven-rigidity.md). Over a residue field the no-shared-zero rule changes. The following exact criterion and digit recursion hold for **every** dimension, triangular or not.

Fix a prime p≥5, write a=j and b=m−j, and let a_i,b_i be their base-p digits. For a fixed k≥1 the simultaneous reads

    K_(3p^i)(j;m) ≡ K_(4p^i)(j;m) ≡ 0 (mod p),  i=0,…,k−1

hold if and only if **a_i+b_i≤2 for every i<k**. Thus writing m_i for the digits of m, the exact number of shells surviving those reads is zero if any m_i>2 below k; otherwise it is

    (floor(m/p^k)+1) · product_(i<k)(m_i+1).

The dimension test alone does not name a shell: when m_i≤2, surviving shell digits can independently be any j_i from 0 through m_i below k, with any allowable high part.

To prove the first-digit test, the recurrence gives 4K_4=uK_3−(m−2)K_2, where 2K_2=u²−m and 6K_3=u(u²−3m+2). If m≠2 mod p, a common zero forces u²=m and then u(1−m)=0, giving (m,u)=(0,0),(1,±1). If m=2 the roots of K_3 are u=0,±2, all with K_4=0. Translating by a_0=(m−u)/2, b_0=(m+u)/2 in F_p, the corresponding digit pairs are exactly the six pairs with integer total at most two.

For subsequent digits use the characteristic-p factorization

    (1−z)^a(1+z)^b = product_i (1−z^(p^i))^(a_i) (1+z^(p^i))^(b_i).

Once all preceding digit tests passed, the factors below i have total degree at most 2(1+p+…+p^(i−1))<p^i and constant coefficient one. Only that constant can feed a coefficient whose index is divisible by p^i. The two tested coefficients at i therefore reduce to the same first-digit test on a_i,b_i, with higher factors unable to contribute since 4<p. This is a conditional no-carry argument; in a failed digit branch those lower factors cannot simply be discarded. The shell count follows because a_i+b_i≤2 forbids carries in addition below k, or equivalently borrows in computing b=m−j. This is a modular coefficient test, not a statement about lifting its vanishing to powers of p or a proof of absolute-shtuka.

At order 13 (m=66) the first pair of probes leaves **28, 7, 12** shells mod 5, 11, 13, respectively, and none mod 7. In each of the first three cases the next pair resolves every remaining shell. At fixed p, the worst case for the two-probe protocol is exactly a dimension with every digit ≤2; then some shells remain blind to all these pairs. The no-carry criterion names them instead of treating this as an unexplained loss of precision.
