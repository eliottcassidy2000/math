# The marked Pollock partner has an exact prime-power law

2026-12-11. In [Gauss's Segre cubic screen](gauss_pollock_virtual_segre_local_density_marked_petersen_20261211.md), keep a literal prospective partner of the distinguished sixth entry 1 by requiring r_1=-1 modulo the screening modulus. Conditional on that equality, the cubic divisibility test is *exactly the product test on three sums*. This distinguishes occupancy of a partner slice from the ambient local density. It also gives the conditional law at the coalescing dyadic node without recourse to smooth approximations.

Let F_d(p,h) be the probability that a product of d independent Haar p-adic integers is 0 modulo p^h. Put F_d(p,h)=1 for h≤0. For h≥1,

    F_d(p,h) = p^(-h) sum_(j=0)^(d-1) binom(h+j-1,j) (1-1/p)^j.

For odd p, given r_1=-1, the probability that G=(1+sum r_i^3)/3 vanishes mod p^k is F_3(p,k). For p=2 and k≥1 it is

    (3/4)*2^(-(k-1)) + (1/4)*F_3(2,k-3).

In particular for a fixed odd p the marked probability is asymptotic to (1-1/p)^2 k²/(2p^k), whereas for two specified partners it has order k/p^k, and for three it has order p^(-k/2) (the latter two exact laws are below). This is a local incidence result, not a further global diameter bound.

## One exact partner

The other four coordinates a,b,c,d sum to zero. With d=-(a+b+c),

    G = - (a+b)(b+c)(c+a).

The three pair sums have transformation determinant of absolute value 2. At odd p they are independent and uniform. At p=2 their image is the even-sum sublattice in Z_2³, with its uniform probability measure. With probability 3/4 exactly two are odd, giving valuation of the third as one plus a geometric variable. With probability 1/4 all three are even; divide by two and get three independent Haar Z_2 entries. This gives the displayed formula. For independent integers, each valuation is the number of Bernoulli failures before the next success with success probability 1−1/p; at least h failures are seen before the d-th success exactly when the h-th failure precedes it. Count its possible position after j successes to obtain F_d.

## Multiple prospective partners

With two prospective partners the three remaining coordinates a,b,c sum to one. The same cubic calculation gives G=-(a+b)(b+c)(c+a), because a³+b³+c³=(a+b+c)³−3(a+b)(b+c)(c+a). Now the three factors have sum 2. Any two are independent Haar coordinates, since for example b+c=1−a and c+a=1−b. Define D_p(k) for k≥1 by

    D_p(k) = [3(p-2)/p²] p^(-(k-1)) + (3/p²) F_2(p,k-2),

and D_p(k)=1 for k≤0. This is the exact probability that three factors with a prescribed unit sum have product valuation at least k. Modulo p there are three disjoint pair intersections and 3(p−2) points on exactly one line. At a pair intersection the third factor is a unit and the first two lift independently. With odd p the sum 2 is a unit and the answer is D_p(k). With p=2 the pair of free digits gives the same 3/4 exactly-two-odd versus 1/4 all-even split; on dividing all three even factors by 2 their sum is 1. The answer is

    (3/4)*2^(-(k-1)) + (1/4)*D_2(k-3).

With three assigned partners the remaining coordinates satisfy a+b=2, so G=2(a−1)². The probability is p^(-ceil(k/2)) at odd p, and 2^(-max(0,ceil((k−1)/2))) at 2. With four assigned partners the sole remaining coordinate is 3 and G=8. With five assigned partners, the constraint sum r_i=-1 allows such a residue only at p=2 and k≤2, where it is the same singleton as the four-partner intersection.

All of these conditional probabilities apply literally to unrestricted uniform residues on the corresponding affine sections. Thus one can obtain an exact union law by inclusion–exclusion: put L_j for the conditional probabilities above, j=1,2,3,4, put L_5=1 at p=2, k≤2 and 0 otherwise, and write

    Pr(G=0 and at least one r_i=-1 mod p^k)
      = sum_(j=1)^4 (-1)^(j-1) binom(5,j) p^(-jk) L_j + p^(-4k) L_5.

This uses the count of r_1,...,r_5 with sum -1, namely p^(4k), as the ambient population. Separate statements apply to raw B'+1: at p=3, lowering the tested exponent by one gives the raw divisibility probability, while keeping the partner constraints at their original depth. In particular the single slice asymptotic cannot be multiplied by five to account for all overlap strata near a node.
