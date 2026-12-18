# The first three Smith layers of a punctured interpolation cluster

The [first-layer count](https://github.com/eliottcassidy2000/math/blob/38c2c4103dcc6701c29b6749ca1261dd5015b244/research/heraclitus-absolute-shtuka-all-k-site-punctures-exact-prime-rank.md) counts the dimensions hidden by all k-site charts. Here are exact second and third layers on arbitrary valuation boards. First split into unit-separated residue clusters by CRT, as in the cited proof. A cluster with m<=k makes no contribution. For a cluster with m>k, write s for the smallest pairwise valuation in that cluster, and let r_i count its Smith exponents at least i.

- r_1=m−k.
- If s>=2 then r_2=m−k. If s=1 then r_2=m−k−1.
- If s>=3 then r_3=m−k; if s=2 then r_3=m−k−1.
- If s=1 and m=k+1 then r_3=0. For s=1 and m>=k+2, let the normalized board be the addresses shifted to the cluster center and divided by the uniformizer. Then r_3=m−k−1 in exactly these cases: for k=1, the normalized board has exactly two occupied residue classes; for k>=2, exactly two classes, one of them a singleton. In all other cases r_3=m−k−2.

## Lifting the leading layer

A direction of Smith depth at least j is exactly a residue polynomial g mod π for which g/π can be written as π^(j−1) times an element killed by π^j. Equivalently its numerator g lifts mod π^j to a polynomial divisible by every k-chart root polynomial modulo π^j. Shifting the center to zero puts the first directions in degrees k through m−1.

Write the addresses as π y_i in the s=1 case. For subset B of size k, put S_B=Σ y_i and T_B=Σ_(i<j) y_i y_j. Modulo π³ the monic root polynomial is X^k−π S_B X^(k−1)+π² T_B X^(k−2), omitting nonexistent terms for k=1. Its remainders of X^k and X^(k+1) are respectively

    π S_B X^(k−1) − π² T_B X^(k−2),
    π²(S_B²−T_B) X^(k−1).

All higher powers have zero remainder at this precision. Modulo π², the coefficient at X^k must vanish in the leading residue direction, because the S_B are not all equal: exchanging one site can exchange two distinct normalized residues. All other high coefficients are free. For the next lift write the coefficient of X^k as π a and the coefficient of X^(k+1) mod π as b. There is only one nontrivial condition: a S_B+b(S_B²−T_B) must be constant over B, since the common lower coefficient at X^(k−1) can cancel a constant. Thus b remains free exactly when S_B²−T_B is an affine function of S_B in the residue field.

For k=1 this reduces to asking when y² is affine on the occupied residues: exactly when there are at most two, and s=1 excludes one. For k>=2, exchange distinct residues x,y across a fixed (k−1)-subset C. The quotient of changes in S²−T and S is x+y+Σ_C. With three distinct residues, take C disjoint from three representatives (possible as m>=k+2), and compare two exchanges with a common endpoint; the quotients differ. With exactly two residues and both multiplicities at least two, remove one representative of each and choose C with two different counts in the first residue class. This is possible since 1<=|C|<=m−3. The quotients again differ. With a single outlier every such C uses only majority sites and the quotients agree, so the affine relation holds. This works in every residue characteristic. In the s=2 case instead write the addresses as π² y_i; the same first-order exchange now removes the coefficient of X^k at the third layer. If s>=3 the chart polynomials reduce to X^k mod π³ and no direction is removed there.

For k=2 on addresses (0,2,4,6) over Z_2, the normalized split is 2+2 and the ranks are 2,1,0. On (0,2,4,8) the split is 3+1 and the ranks are 2,1,1. This shows exactly where the outlier enters in the [two-deletion classification](https://github.com/eliottcassidy2000/math/blob/5890d3ab27c3e5bf2f6c6a098dde2d8d046407d3/research/hardy-shtuka-two-mark-punctures-exact-obstruction.md), without restricting this layer test to two deletions. The [thin first split](https://github.com/eliottcassidy2000/math/blob/c892f8ac9175dfde9b05fce1e7adef92ae0ce6ee/research/weil-multi-puncture-thin-first-split-newton-staircase.md) remains a full Smith formula in its own regime.

Three archive distinctions are used: the [marked deck](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-row-deck-completion/archive-notes.md) keeps which site is exchanged; [local updates](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/local-update-global-read/archive-notes.md) distinguish first-order transport from a quadratic correction; [ramified Frobenius](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/ramified-frobenius/archive-notes.md) keeps the residue layer separate from the marked integral lift. This is finite local interpolation, not global shtuka descent.
