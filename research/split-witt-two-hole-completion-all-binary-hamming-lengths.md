# Two missing centers always complete an extended binary Hamming-length face

Let d be a power of two, d≥8, and N=2^(d−1)/d. On either parity shore of the d-cube, every distance-four set of size N−2 extends uniquely to a distance-four set of size N. This applies to nonlinear sets. The d=8 case is the [earlier exhaustive completion](https://github.com/eliottcassidy2000/absolute-shtuka/blob/f04cb2f3850885f1d0832c9561df512bf84e0ee0/sources/split-witt-eight-shore-two-hole-completion-five-mark.md). For d≥16 the new step is to rule out both balanced residual cases analytically. In the mixed open/closed neighborhood model this gives the exact five- and six-mark center maxima 2N−5 and 2N−6 at all these lengths.

## Setup

Write W for the 2d uncovered vertices on the opposite parity shore. For proper nonempty coordinate sets I put χ_I(x)=(-1)^(sum of x_i on I) and M_I=Σ_W χ_I. Exact neighbor summation gives M_I=−(d−2|I|)Σ_C χ_I on the given center set C. As |C| is even, M_I is a multiple of 2(d−2|I|), and |M_I|≤2d. In particular M_I=0 at |I|=d/2. Orienting individual coordinates only changes the signs of moments and preserves constant row parity.

Use the [biased and single-class completion lemmas](https://github.com/eliottcassidy2000/math/blob/a240d8274f58ec3ea6c78860565743b9ae29b8aa/research/split-witt-two-hole-biased-completion-and-walsh-classes.md). They reduce to W balanced in every coordinate, with coordinate classes defined by nonzero pair correlation (including identity). Within each class signs can be oriented so that two distinct columns differ in exactly four rows, and their discrepancy plane is balanced in every coordinate. Different classes have zero pair moment. If a correlated pair exists, the [fourth-moment class bound](https://github.com/eliottcassidy2000/math/blob/4b5b565dded6e682d8ed1265a3d171b9767dc053/research/heraclitus-witt-balanced-two-hole-three-walsh-classes.md) gives at most three classes. Thus the remaining cases are at least two classes with one class of size at least six, or all pair moments zero.

## Correlated case: two-row atoms force all coordinates into the same class

Choose such a large class K and fix a reference column i in K. For each j≠i in K, the discrepancy E_ij contains two rows of each sign of i. Two distinct sets E_ij,E_ik intersect in two rows, because all three pairwise column distances are four. The intersection meets each sign of i once: otherwise on the four rows E_ij the column k would be constant, contrary to balance on this plane. Consequently on each reference sign, the two-element subsets furnished by E_ij are distinct and pairwise intersect. Any family of at least four distinct pairwise intersecting two-element sets is a star: the only pairwise intersecting family without a common vertex is the three edges of a triangle.

The two star hubs, one on each reference sign, make a two-row atom A_i. The two leaves labelled j make A_j. These atoms are disjoint. For arbitrary distinct j,k in the class the discrepancy E_jk is A_j∪A_k (including when one label is the reference). On an atom A_j all class columns except j have the same sign a at each row, and that common sign takes opposite values on the two rows. At the reference atom the common sign is minus the reference sign; at a leaf atom it is the reference sign.

Let l be an outside column. For distinct j,k choose m∈K different from j,k. On E_jk, χ_m=a. Global pair moment M_ml=0, and thus

    M_jkml = M_ml − 2 Σ_(E_jk) χ_m χ_l = −2 Σ_(E_jk) a χ_l.

The right side has magnitude at most eight; the weight-four moment is a multiple of 2(d−8)≥16. Hence Σ_(A_j∪A_k) aχ_l=0. Also Σ_(A_j∪A_k) χ_l=0 by discrepancy-plane balance. For each of these two functions, all pair sums of the atom sums are zero, so with at least three atoms each atom sum itself is zero. But on a two-row atom, balance of χ_l requires opposite signs, whereas balance of aχ_l with a opposite on the two rows requires equal signs. Contradiction. This excludes every multicomponent case having a correlated pair.

## Orthogonal case: a tight strength-three array violates the middle layer

Assume all pair moments vanish. Suppose a triple moment is nonzero. Orient so the triple product is negative on a set E of exactly six rows and positive elsewhere; this uses its only nonzero magnitudes 2(d−6). For any outside coordinate l, M_Il=−2Σ_E χ_l by global balance. Since weight four has least nonzero magnitude ≥16, every outside coordinate is balanced on E. For each outside pair l,m, M_Ilm=−2Σ_E χ_lχ_m by orthogonality.

At d≥32, the weight-five multiplier forces this last moment to vanish. Two balanced sign columns of length six cannot be orthogonal: the disagreement count between balanced columns is even, not three. At d=16 the multiplier is 12; as each summand is a sign, the only possible pair inner products on E are 0 or ±6. Zero is still impossible, so all 13 outside columns coincide up to signs on E. Their product is then one of those balanced columns up to sign (13 is odd). Yet the full product is constant by parity and the inside triple product is constant on E, so the outside product must be constant. This is a contradiction too.

All moments of weights 1,2,3 therefore vanish. Fix a coordinate i. The 2d functions χ_J and χ_iχ_J, with J either empty or a singleton outside i, form an orthogonal basis of the 2d-row function space: products of distinct functions in this family have degrees 1 to 3. Their square evaluation matrix thus has orthogonal *rows* as well. Two distinct rows x,y agreeing at i have inner product zero on these functions, which by factoring this product matrix implies their length-d coordinate sign vectors are orthogonal. As i can be any coordinate, every pair of distinct rows is either orthogonal or antipodal. There are 2d rows in d real coordinates, so all rows have an antipode: there can be at most d mutually orthogonal directions.

Now fix one row x. Since every middle-layer moment vanishes, we must have

    0 = Σ_(|I|=d/2) χ_I(x) M_I
      = Σ_(y∈W) [z^(d/2)] (1+z)^(d−dist(x,y)) (1−z)^dist(x,y).

For y=x or its antipode the coefficient is +binom(d,d/2). For each of the 2d−2 orthogonal rows it is [z^(d/2)](1−z²)^(d/2)=+binom(d/2,d/4), since d/4 is even. This sum is strictly positive, contradiction. The orthogonal case is excluded. This uses the same exact Walsh-neighbor multiplier twice: first for coarse quantization at low order, then for a forbidden middle layer.

## Uniqueness and sharp budgets

The surviving W is the disjoint union of two missing centers' open neighborhoods. Any different candidate center shares at most two neighbors with either one, so its d-point neighborhood cannot be contained in W. Thus the two missing centers are named uniquely.

For two shores in the mixed mark model, distance-one contacts form a matching; marked centers must be unmatched. When one shore completes, each missing center in its completion can account for at most one unmatched center in the other shore. The first shore's unmatched centers are at most the number of holes in the other shore's cardinality, since all matched centers use distinct opposite partners. Thus marks are at most the combined deficit whenever either shore can complete. The [one-hole theorem](https://github.com/eliottcassidy2000/absolute-shtuka/blob/6b99cbd795b478e74ccf4e1d104bacb5d2f1d97e/sources/split-witt-one-hole-parity-face-rigidity.md) together with this two-hole theorem guarantees that at combined deficit at most five one shore completes. At least five marks therefore require deficit≥5, and at least six require deficit≥6. These bounds are attained by taking opposite translates of a full extended Hamming shore and deleting respectively five or six centers of one shore; the original cross contacts were a perfect matching. Three-hole shores can fail completion at d=8, so this argument does not automatically extend to seven marks.

Puncturing any coordinate also gives the ordinary length d−1 binary distance-three version: parity extension and puncturing are inverse on the chosen shore, and a completed perfect face punctures to a perfect radius-one code. This removes two codewords, not two coordinates. The argument is entirely about finite binary syndrome geometry; it does not give cross-prime descent.
