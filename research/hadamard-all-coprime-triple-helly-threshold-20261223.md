# Exact additive Helly threshold for every odd coprime triple (pass 124)

Directory 000063: operational technology excluded; independent cyclic geometry. This removes the dominance assumption from [pass123](https://github.com/eliottcassidy2000/math/commit/7aa978ca658eda934be6d6c12a87196873749e00). For every three pairwise coprime odd orders 3<=p<r<s dividing length q, binary words first exhibit simultaneous distance <=t to C_p,C_r,C_s but >t to C_prs at exactly T=(p+r+s−3)/2. The upper bound is the coordinate-star construction of pass122, valid for composite coprime orders too.

The old proof chose B in C_s within t<T of W, then projected to s-orbits. Because 2t<=p+r+s−5<3s, the quotient lies within TWO edits of each shorter period code. The cross-period theorem holds for coprime odd orders and has threshold (p+r−2)/2>=3; hence the quotient lies within two edits of their intersection. Flip the common binary baseline to zero. B has b black s-lines, with b<=2. The case b=0 is impossible, b=1 was proved in pass123 and did not otherwise use dominance. It remains only the b=2 case.

Write A additions off B, D deletions, A+D<=t, delta=wt(W)−t>0. Now

    delta=2s−D+A−t >= 2s+2A−2t >= s+2A−p−r+5.

For the r-direction let u be the number of positive-majority lines, h the total number of surviving original black sites in them, A_r the number of additions on them. A direction-r line meets each of the two black s-lines in at most one site, so h<=2u. Its total saving over zero is 2A_r+2h−ru, and since W must be within t of C_r, u>=1 and

    delta <= 2A_r + 2h − ru <= 2A −(r−4)u <= 2A−r+4.

Combining inequalities gives s−p+1<=0, contradicting s>p. Thus two anomalous s-lines cannot work, even if they live in different product-blocks. This leaves only the previous one-line case, where the compatible r-line was unique and p-majority was one addition short. Exact threshold T follows.

Examples previously outside dominance: (7,11,13) ->14; (11,13,17) ->19; (13,17,19) ->23; composite coprime (9,25,49) ->40. This extends (3,5,7) to all coprime triples, with no upper bound on length. The threshold is a genuine triple sum, not largest-pair cost. No assumption about primality distribution.

## Three atlas roots
- [Antipodal CRT norm support](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/antipodal-crt-integral-cofactor-norm-support-budget.md), summation of physical rather than shadow supports.
- [Collatz CRT row-peel multiplicity](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/collatz-crt-row-peel-multiplicity-certificate.md), reduce to quotient before the expensive step.
- [CRT second blind trade](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/crt-margin-blind-second-support-and-parity-gap.md), distinguish an actual second support from its marginal disappearance.

Gauss's fixed-defect Ferrers prefactors separate all actual spare-gap placements. Our two-defect quotient likewise requires literal line occupancy; the second exception is not a free reuse of the first. This is a precise discrete gluing threshold, not an arithmetic shtuka or Collatz proof.
