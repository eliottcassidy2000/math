# The two signs share an exact exterior spectral decomposition

2026-12-16. Conditional on [Riemann's 90-site mod-five equality word](https://github.com/eliottcassidy2000/math/blob/31352c05c52490e8bc0c0c033344ddd4ad890c00/research/moore57-mod-five-eigenword-support-at-least-ninety.md). This answers [the common-site question](https://app.slack.com/archives/C0CR5PHT4LR/p1797390309270409) extending the [separate packet Gram fingerprints](https://github.com/eliottcassidy2000/math/blob/b5e18a762bf5725b0e0972831d57a312e0722dec/research/moore57-support90-packet-gram-local-cycle-fingerprints.md). No Gewirtz marking is used.

Let S be all 90 support sites, C their disjoint-cycle adjacency, R the 90-by-3160 incidence from S to its complement, and D the adjacency on those 3160 exterior sites. The common ambient frame is the **whole** exterior, not a separate 90-column set for each sign. In this frame the two centered sign banks are orthogonal and the complement of the complete support read has only two eigenvalues. Explicitly the exterior spectrum is:

- 1639 copies of 7 and 1430 copies of -8;
- 27+9 sqrt(10) and 27-9 sqrt(10), each once;
- -1-lambda for the 89 eigenvalues lambda of C on the orthogonal complement of the support constant.

The final term includes one signed constant mode at -3, and two orthogonal named banks of dimension 44, one per sign. Since -1-lambda lies in [-3,1], the three contributions are spectrally disjoint. In particular the unlabelled exterior spectrum recovers the pooled multiset of support-cycle lengths, but this calculation alone cannot allocate them to signs.

## Derivation

Write s=1_S, o=1_exterior, q=R^T s. Block multiplication in the Moore identity A²+A=56I+J gives
```
RR^T = 56I + ss^T - C - C²,
DR^T = o s^T - R^T(I+C),
Do = 57o - q.
```
The cross block of RR^T between the two signs is exactly the all-ones matrix: each opposite pair has exactly one common neighbor, a two-packet. For same-sign support contrasts this makes the two exterior images orthogonal on the same 3160 sites. On the full support contrast s^perp the Gram is the positive operator 56I-C-C², so the map is injective and intertwines C with -I-D. For an individual cycle Fourier mode v with Cv=lambda v, divide R^Tv by sqrt(56-lambda-lambda²) to transfer unit normalization. The support sign vector maps to five times the exterior signed five-packet indicator; this is the one additional -3 mode between the centered sign banks.

The exterior constants span E=span(o,q). They are independent since q has values 0, 2 and 5. They are orthogonal to the transferred contrast by the Gram formula and the constant support degree 55. Since Cs=2s, the two-dimensional matrix on (o,q) has columns (57,-1) and (90,-3), giving the stated conjugate eigenvalues. All remaining exterior vectors x are in ker R and have coordinate sum zero. Extending such x by zero on S makes the Moore identity give (D-7I)(D+8I)x=0.

For multiplicities, on each unit support contrast v of cycle eigenvalue lambda and its unit transferred image, the full adjacency acts as
```
[ lambda                 sqrt(56-lambda-lambda²) ]
[ sqrt(56-lambda-lambda²)          -1-lambda     ] .
```
Its roots are 7 and -8. Thus 89 modes of each are used. The full adjacency on span(s,o,q), regarded on the full vertex set, contains the global 57 constant. Its trace is 2+57-3=56, so the other two must be 7 and -8. Subtract these 90 contributions of each sign from the Moore multiplicities 1729 and 1520. To reconstruct the pooled cycles, restore the one discarded support constant eigenvalue 2 to the reflected band. The trace of C^k counts closed walks; for any potential cycle of length l, its contribution to trace C^k beyond the walks with zero displacement first occurs at k=l, with 2l walks. Subtract lengths in increasing order to recover every cycle count.

## Named cross-sign consequence

The projection onto the positive centered bank kills every negative five-packet coordinate vector, and conversely. Indeed its R column has no entries in the opposite support sign. Moreover all mixed D powers between a positive five-packet P and a negative five-packet Q have the *same* contribution from the three observable parts (the two centered banks, the signed line, and E), independent of P and Q. The first two banks contribute zero; on the signed line the component is -(-3)^k/180 for D^k; on E both packets have the same projection because both have q=5. Thus differences between mixed P,Q walk counts can only come from the 7/-8 residual. If (P,Q) and (P',Q') are two such pairs, their off-diagonal identity entries are both zero, so the two residual projector differences are negatives of each other. Evaluating at k=1 then gives the pointwise law
```
(D^k)_{PQ} - (D^k)_{P'Q'}
   = (7^k-(-8)^k)/15 * (D_{PQ}-D_{P'Q'}),   k>=0.
```
In particular any two mixed pairs with the same adjacency bit have identical exterior walk counts at *every* length, though their named common neighbors need not coincide. At length two the coefficient is -1, consistent with the unique-common-neighbor rule (a mixed pair has no common support neighbor); at length three the coefficient is 57. This is a common-frame compression, not an exclusion of the word or of Moore-57. A next test is to mark intermediate packet types rather than count unrestricted walks: this formula shows exactly what unrestricted walk counts cannot distinguish.
