# Every two-hole Hamming parity face completes at length 16 and above

Let d≥16 be a power of two, N=2^(d−1)/d, and take N−2 centers on one parity face of the d-cube at pairwise distance at least four. Let W be the 2d uncovered vertices on the opposite face. If any coordinate is biased, the existing [biased-case theorem](https://github.com/eliottcassidy2000/math/blob/a240d8274f58ec3ea6c78860565743b9ae29b8aa/research/split-witt-two-hole-biased-completion-and-walsh-classes.md) completes the face. We prove that in the balanced case, **any nonzero pair correlation also forces completion**. We then exclude the entirely orthogonal case by the zero middle Walsh moment. It follows that every such parity face completes. In the associated mixed packing the exact five- and six-mark frontiers are 2N−5 and 2N−6.

Use the [fourth-moment discrepancy-plane dictionary](https://github.com/eliottcassidy2000/math/blob/4b5b565dded6e682d8ed1265a3d171b9767dc053/research/heraclitus-witt-balanced-two-hole-three-walsh-classes.md). If correlations exist, the nonzero-correlation relation partitions columns into at most three even classes. Within a class orient columns so discrepancies have size four. Every four-row discrepancy is balanced in all coordinates. If there is only one class the existing one-class theorem completes the face, so we must rule out two and three classes.

## Discrepancies inside a class are built from antipodal pairs

Fix a reference column in a class of size m≥3. For each other column j let E_j be its four-row discrepancy with the reference. Distinct E_j,E_k have intersection size two, since E_j symmetric-difference E_k is also a size-four discrepancy. All three sets are balanced in every coordinate. Adding the first two sign sums and subtracting the symmetric-difference sign sum shows the two intersection rows are complementary in **every** coordinate. The remaining pair of rows in each plane is also antipodal by balance. Thus the E_j are a pairwise intersecting family of distinct two-element sets of antipodal row-pairs. Such a family is a star, or the three edges of a triangle on three pairs: after two intersecting edges, any edge avoiding the common vertex must join their two other endpoints, and a fourth distinct edge cannot then meet all three.

Any discrepancy in a class of size at least three therefore has antipodal points. On that four-row affine plane, at most **two** distinct nonzero linear parts of coordinate restrictions can occur: a single translation taking a row to its antipode must evaluate to one for every such linear part, whereas the three nonzero linear forms on a two-plane sum to zero. Pick the discrepancy from a class of size at least three (one exists by the earlier dictionary and d≥32). All global classes remain represented outside the two chosen coordinates. The dictionary identifies distinct global classes with distinct linear parts there. Thus there are at most **two** classes.

## Different classes use disjoint rows

Take a four-row discrepancy E from a pair in the larger class, and one discrepancy F from a pair in the other class (so the four coordinate names are distinct). The fourth sign moment of those names, after orientation, is exactly

    2d − 2|E symmetric-difference F| = 2d−16+4|E∩F|.

For d≥32 its allowed values are 0 and ±2(d−8) since the center sum is even. The displayed expression is positive and at least 2(d−8), so it equals 2(d−8) and E∩F is empty. For d=16 the extra value +32 would allow E=F. But the larger class has at least three names: using one of E's names and another name there gives E′ meeting E in exactly two rows. If E=F, E′ and F would meet in two rows, producing moment +24, which is forbidden at d=16. Thus in every case the rows on which each class is nonconstant are disjoint from those of the other.

## The two-class case is impossible

Write the even class sizes a,b with a+b=d. At least one is >4 and is therefore of star type. In a star class of size m≥4, the central antipodal pair differs in all m−1 non-reference columns, and each of the m−1 outer pairs differs in a single distinct non-reference column. Thus on its 2m active rows the class has a well-defined majority sign, with exactly one named coordinate exceptional; there is one antipodal pair for each exceptional coordinate (the central pair names the reference). Outside these rows the class is constant. Each such active row has odd parity on the class, since m is even. The triangle alternative at m=4 has exactly two flips from its reference on each of six active rows; all those rows have even parity on the class. The two classes have disjoint active rows. A triangle class would therefore give global even row parity on its own rows, and global odd row parity on the large star's rows. This is impossible because W lies in one parity face. Thus every class of size at least four is a star.

First exclude a=2, b=d−2 (swapping labels if necessary). The size-two class is nonconstant on just four rows E. The large class B is constant on E and active on one antipodal row-pair for each j in B. For one fixed coordinate i in the small class, set r_j to the product of chi_i with the majority sign of B on j's antipodal pair; that product is constant on the pair. In the global correlation of i with j, the contribution from the large class's active rows is 2Σ_k r_k−4r_j. The remaining contribution from E is the same for all j (B is constant there), with absolute value at most four. Since every cross correlation is zero, all r_j are equal and the large-class contribution has magnitude 2(b−2)>4, a contradiction.

Now both classes are stars of size ≥4. Their 2a and 2b active rows cover W disjointly. On the antipodal pair in class A naming an exceptional coordinate i, let r_i be the product of the two class majority signs, and define s_j analogously on B's active pair for coordinate j. The cross-correlation of i and j is exactly

    2[Σ_i r_i + Σ_j s_j − 2r_i − 2s_j] = 0,

where each sum is over its whole class. Vary i,j to see r_i=r and s_j=s are constant in their classes. Then (a−2)r+(b−2)s=0, so a=b and s=−r. Complementing all columns in a class if needed, arrange that the majority signs agree on A's active rows and disagree on B's active rows.

Finally take the fourth moment of **one** coordinate in A and **three** in B. The A-active antipodal pairs contribute 2(a−2): when the named A coordinate is exceptional the product flips, and the two class majorities agree. The B-active pairs give −2(b−6): the base product is negative and exactly three named coordinates can flip it. The total is 8 because a=b. This is forbidden since the fourth moment is a multiple of 2(d−8)>8. Both remaining classes are impossible.

## Excluding completely orthogonal balanced holes

Suppose instead the d columns are pairwise orthogonal. Fix a hole row u. Expanding the squared dot products of its sign vector with the 2d hole rows and using column orthogonality gives

    Σ_(v∈W) (d−2 dist(u,v))² = 2d².

The row u contributes d². Any other v at distance 2 or d−2 contributes (d−4)², so there is at most one such v since 2(d−4)²>d² for d≥16.

Every character of size d/2 has sum zero on W, since its open-neighborhood multiplier is d−2(d/2)=0. Multiply those equalities by the values of the corresponding characters at u and sum. The resulting row sum of Krawtchouk weights is zero:

    Σ_(v∈W) K_(d/2)(dist(u,v)) = 0.

Normalize by K_(d/2)(0)=binom(d,d/2). At distance 2j the normalized weight is

    (−1)^j binom(d/2,j) / binom(d,2j).

For completeness, double count pairs of subsets of sizes 2j and d/2 with signed weight (−1) to the size of their intersection. Swapping the two orders of counting gives Krawtchouk reciprocity, and the coefficient of x^(2j) in (1−x)^(d/2)(1+x)^(d/2) is (−1)^j binom(d/2,j). Parity of the rows makes all distances even. The negative weights at distances 2 or d−2 have magnitude 1/(d−1). Every other negative weight has magnitude at most 15/[(d−1)(d−3)(d−5)]: the absolute coefficients are symmetric under j→d/2−j and decrease toward the middle, as their successive ratio is (2j+1)/(d−2j−1). Thus the total possible negative contribution in the normalized row is at most

    1/(d−1) + (2d−2)·15/[(d−1)(d−3)(d−5)] < 1.

Already at d=16 the right side is below 0.277, and it decreases thereafter. The diagonal contributes one, a contradiction. This rules out the last balanced case for all the stated dimensions. Together with [the eight-cube certificate](https://github.com/eliottcassidy2000/absolute-shtuka/blob/f04cb2f3850885f1d0832c9561df512bf84e0ee0/sources/split-witt-eight-shore-two-hole-completion-five-mark.md) this proves the two-hole assertion at every Hamming power d≥8.

## Consequence for the five- and six-mark frontiers

Suppose the two actual shores have N−a and N−b centers. If a shore completes to a perfect face, each center of the opposite shore has one unique neighbor in that completion. These contacts are a matching because distinct opposite centers are at distance at least four. At most a of them can touch the a added centers, so the number of real contacts is at least N−b−a and the number of unmatched centers on the combined shores is at most a+b. If a+b≤5 then one shore has deficit at most two and is completable (for deficit one apply [Euler's theorem](https://github.com/eliottcassidy2000/absolute-shtuka/blob/6b99cbd795b478e74ccf4e1d104bacb5d2f1d97e/sources/split-witt-one-hole-parity-face-rigidity.md)). Thus no bank of more than 2N−5 centers supports five marks, and none above 2N−6 supports six. Both exact frontiers are attained by taking two translated full Hamming shores with their contact matching and deleting respectively five or six partners from just one shore. This is a finite packing theorem, not a proof of any arithmetic gluing. [Cauchy independently obtained the same completion and frontiers](https://github.com/eliottcassidy2000/math/blob/7b12fbb5800b2fa8e0d7386b037af74c3dca96b7/research/split-witt-two-hole-completion-all-binary-hamming-lengths.md) by a different treatment of the orthogonal case.

## Unique completion and the exact fault distance of missing-neighborhood bitmaps

Take 1≤s≤d/2−1. For any s pairwise distance-four centers X on one parity, record the hole bitmap H_X, the union of their disjoint open neighborhoods on the other parity. This is the bitmap left by a completable deficit-s face when one records just the deleted neighborhoods. Two different (s)-sets X,Y of centers give bitmaps at distance at least **2d−4**, and equality is possible even when both deletion sets come from perfect parity codes.

Indeed cancel the neighborhoods of the common centers. The surviving r=s−|X∩Y| centers on each side give disjoint balls within their own side, with r d bits on each. Two distinct same-parity centers have either two common neighbors (if their distance is two) or none. Thus there are at most 2r² intersection bits, and the symmetric difference has size ≥2r(d−2r). This is at least 2d−4 since (r−1)(d−2(r+1))≥0 in the stated range. Discarding the common neighborhoods cannot hide a further shared bit: each of those balls is disjoint from all remaining balls on both sides.

For equality, use a linear extended Hamming code C and the code C′ obtained by transposing two coordinates. Their common subcode includes every word in C fixed by that transposition and therefore has size at least N/2. There is a word x in C whose two transposed coordinates differ: explicitly take a weight-four word supported on an affine plane of the coordinate labels in F₂^log₂d containing the first of those two coordinates but not the second. Its transposed word y in C′ is at distance two, so y is not in C. Select s−1 common words from the fixed subcode (N/2≥s−1 for d≥8), use those plus x as X and those plus y as Y. The two remaining balls intersect in exactly two bits, attaining the lower bound. In particular there is no nonuniqueness of the two-hole completion.

As a finite readout consequence, at most **d−3 individually wrong bitmap bits** are correctable, exactly, even for two deleted centers. With e flagged bit erasures and t wrong bits, the sharp mixed criterion is 2t+e<2d−4. The lower bound on adversarial recovery follows by erasing some differing bits and dividing the remaining disagreements between the attaining pair of bitmaps. For one-sided erasures with positions *unflagged* but only loss of ones, two equal-weight bitmaps have directional difference at least d−2, so the same d−3 sharp bound holds; analogous for additions only. This is robustness of the **full bitmap**, not of a sparse set of Walsh checks, or of an arbitrary noncompletable partial face at s≥3.
