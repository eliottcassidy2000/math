# A sharp gap above the single-spike Rule 90 retag rate

This extends the [exact retag sum and eventual recurrence](https://github.com/eliottcassidy2000/math/blob/6335d2395aa86e6d9325804afebf62b692e5ad2d/research/rule90-parity-supported-seed-exact-retag-recurrence.md). This is the finite synthetic Rule 90 compiler, not a bound for actual consecutive primes.

Let P be a nonzero finite binary seed in a compressed parity coordinate. Put S_k(P)=sum_{0<=j<2^k} wt(P(1+z)^j) and alpha(P)=lim S_k(P)/3^k. The referenced recurrence gives existence, and we set alpha(0)=0.

**Theorem.** The minimum alpha is 1, attained exactly by translations of (1+z)^m, m>=0. Every other seed has alpha>=4/3; this gap is sharp, attained by 1+z+z². For two parity sheets evolving simultaneously the total retag rate is the sum of their rates.

## Exact decimation

Write P(z)=E(z²)+z O(z²). Split j by parity, using (1+z)^(2i)=(1+z²)^i, and count the even and odd coordinates separately in each case. This gives

    S_k(P)=S_(k−1)(E)+S_(k−1)(O)+S_(k−1)(E+zO)+S_(k−1)(E+O),
    alpha(P)=(alpha(E)+alpha(O)+alpha(E+zO)+alpha(E+O))/3.

Every nonzero seed has at least three nonzero terms in the recursion: if one parity part vanishes, the other appears three times up to translation; if both are nonzero at most one sum can vanish. With base S_0(P)>=1 this proves S_k(P)>=3^k and alpha(P)>=1.

Translations do not change S or alpha. Multiplying by (1+z)^m changes the time window by shifting m rows. For fixed m and 2^k>deg(P)+m, the new top m rows each consist of two disjoint copies of the corresponding bottom row by (1+z)^(2^k)=1+z^(2^k). The difference is the constant sum of the weights in rows 0,...,m−1. Hence alpha is invariant under multiplying by any fixed power of 1+z.

## Classification and gap

If all four terms in the displayed recursion are nonzero, alpha>=4/3 immediately. Otherwise the three nonzero terms are translations of some R or of (1+z)R, so alpha(P)=alpha(R). Explicitly the four alternatives come from O=0, E=0, E=O, or E=zO. They write P as R(z²), zR(z²), (1+z)R(z²), or z(1+z)R(z²), respectively. Reducing the degree that way preserves whether the seed is a translated binomial power: the forward implication is immediate, and the reverse follows by splitting the exponent of z and 1+z by parity. A seed with alpha<4/3 must descend to a monomial by these alternatives and so was a translated binomial power. Conversely every such power has alpha=1 by invariance. For P=1+z+z² the children are 1+z, 1, 1, z, all of rate one, giving 4/3 exactly.

For support on both spatial parities, the two parts remain on opposite sheets at each time and a Rule 90 comparison uses parents on only one sheet. The faithful labels and all retags can therefore be chosen independently for the two parts, giving an additive budget. In particular combining rates is not the same as pretending two spikes belong to disjoint sheets after compressing their addresses.

Finite independent audit: all 511 nonzero seeds of degree at most 8, extracting alpha from the eventual recurrence at k=7 and 8; exactly 45 attained one and 44 attained 4/3.
