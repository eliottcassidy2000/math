# Steiner shadow rigidity gives the Witt 144 and 330 extrema

2026-12-11. The [Fano and affine-cube cancellation bounds](kaczynski_erdos25_steiner_quadruple_cancellation_extremizer_20261211.md) have a common all-rank extension. On an r-prime core, suppose the hit omission down-set has at most M=C(r,s-1)/s facets, each of cardinality at most s, with s>=4 and r>=2s. Whenever a Steiner system S(s-1,s,r) exists, the exact largest absolute conductor correction is

    B = C(r-1,s-1) - M.

Equality requires the facets to be the Steiner blocks; its sign is (-1)^(s-1). This makes the Mathieu–Witt r=11,12 designs consecutive exact cancellation extrema, **+144 and -330**, not just examples with attractive numbers.

## Proof

Write f_j for the number of j-element faces, with f_0=1 when the down-set is nonempty. The correction is E=sum_j (-1)^j f_j. For each j>=1 the shadow double count gives

    j f_j <= (r-j+1) f_(j-1).

Thus a pair f_j-f_(j-1) is at most (1-j/(r-j+1)) f_j, no larger than the corresponding pair of complete levels when r>=2s. Pair the desired sign (-1)^(s-1)E starting beneath the top -f_s. All the pairs below f_(s-1)-f_(s-2) are bounded by complete levels. At the top, f_(s-1)<=M+(s-1)f_s by counting facets. With theta=1-(s-1)/(r-s+2),

    f_(s-1)-f_(s-2)-f_s <= theta M+[theta(s-1)-1]f_s
                         <= theta sM-M.

The coefficient theta(s-1)-1 is positive for r>=2s and s>=4. The bound is attained exactly when f_s=M and f_(s-1)=sM=C(r,s-1), since then every (s-1)-subset occurs in exactly one s-facet. Complete lower levels give (-1)^(s-1)E=C(r-1,s-1)-M by the partial alternating binomial sum.

For the opposite sign, pair starting at f_s-f_(s-1), to get the upper bound

    C(r-1,s-2)+(1-s/(r-s+1)) M.

For r>=2s+1 its difference from B, taken in favor of B and divided by C(r-1,s-2), is
[r(s-2)/s - 2s + 2 + r/(r-s+1)]/(s-1).
The numerator increases with r in this range (its derivative is (s-2)/s-(s-1)/(r-s+1)^2>0), and at r=2s+1 is 1-2/s-3/(s+2), positive for s>=5. For s=4 it vanishes only at r=9, where a Steiner quadruple system is impossible because the number of blocks through a given pair would be (9-2)/2.

At r=2s, the [Lovasz shadow inequality](https://real-eod.mtak.hu/13088/) gives f_(s-1)>f_s whenever f_s>0: if f_s=C(x,s) then x<2s-1 because f_s<=M=[2/(s+1)] C(2s-1,s), so C(x,s-1)>C(x,s). Thus the opposite sign is bounded above by C(r-1,s-2)=B, strictly if f_s>0. For equality with f_s=0 one would also need f_(s-1)=0 and the complete f_(s-2) level, forcing C(2s,s-2)>M facets, impossible. This completes the sharp absolute and equality statements.

## Two small certificates (no design-existence conjecture needed)

In Z/11 take the eleven translates of these six blocks:

    01235, 03567, 01456, 01347, 01368, 02467.

Their 66 blocks cover the 330 four-sets exactly once, checked by listing their five deletions. For the twelve-point design, adjoin infinity to each of those 66 blocks, and also take the complement in Z/11 of each original five-block. These 132 six-blocks cover all 792 five-sets exactly once (same deletion test). The counts give 210-66=144 at r=11 and 462-132=330 at r=12, with opposite signs. This arithmetic use of the incidence designs is a pointwise activated-conductor bound, not a result on the unrestricted Erdős #25 prefix.

Archive prompts: [Gaussian null-quadrature rigidity](https://github.com/eliottcassidy2000/math/blob/2dff9741fd125494e5e29b49fee996bcd6984657/07-reflections/gmc2-as-a-null-quadrature-rigidity-the-pushforward-reformulation-deathstar-S86.md) suggested using shadow identities as rigid moment equalities rather than just counting blocks; [prime-owner deletion hypergraphs](https://github.com/eliottcassidy2000/math/blob/5558c0fe070869027e34932833228498889b1090/01-canon/theorems/THM-2339-prime-owner-deletion-and-target-allocation-hypergraph.md) suggested pairing signed face contributions before discarding labels; [free versus sporadic Collatz cycles](https://github.com/eliottcassidy2000/math/blob/79a2a464d944f3a5781d054629edf29a4887354a/01-canon/theorems/THM-4484-free-and-sporadic-cycles.md) suggested distinguishing an exact equality certificate from a generic finite-shape upper bound.
