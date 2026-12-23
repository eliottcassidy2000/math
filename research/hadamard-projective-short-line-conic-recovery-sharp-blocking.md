# Sharp blocking of short projective recovery banks

Follow-up to the finite-projective evaluation geometry in source 000205 and the peer's target-line/conic threshold. This is standalone projective interpolation. For the classical small dependent configuration classification, see Alain Couvreur, [The dual minimum distance of arbitrary-dimensional algebraic-geometric codes](https://arxiv.org/abs/0905.2345), Propositions 7.3–7.5. We do not claim a new general code construction.

Work in PG(2,q), target point O, homogeneous forms of degree d, 2<=d<q. A bank recovers O if their evaluations determine the evaluation at O (equivalently any degree-d form vanishing at all bank points vanishes at O). Points have fixed representatives, so statements concern spans and vanishing, independently of scaling.

## All first nonlinear recovery banks

If a bank of <=2d+1 other points recovers O but has no d+1 points on a line through O, then it has exactly 2d+1 points, and together with O lies on a plane conic, with no d+2 of the total points collinear.

This follows from Couvreur's minimal configuration theorem: choose a minimal recovery subset, making its evaluation dependence with O minimal. Below 2d+2 total points a minimal dependence requires d+2 collinear points. Without a target line that is impossible. At 2d+2 total, a minimally linked set with no d+2 collinear points lies on a plane conic. Extend scalars to the algebraic closure if needed; evaluation ranks are unchanged. Conversely a smooth conic through O yields recovery by restricting to degree 2d on its projective-line parameter, and a split conic with d+1 points on each component, omitting the intersection, yields recovery by successive interpolation on the two lines. In the latter case O lies on one of the two components.

The conic is uniquely determined: two different conics sharing more than four distinct points must share a component, and in the reducible case each used component contains d+1>=3 of the points, determining both components. The defining plane is unique as the set is not collinear. Thus for rational points over F_q the plane and conic descend; a reducible conic with non-rational component lines cannot have enough rational points away from their intersection. Counts per target in PG(2,q):
  smooth: q^2(q^2-1) C(q,2d+1)
  split: (q+1)q^2 C(q-1,d) C(q,d+1).
For smooth conics use orbit-stabilizer PGL(3,q)/PGL(2,q) giving q^2(q^3-1) total smooth conics; incidence symmetry gives q^2(q^2-1) through O, and each has q other rational points. For the split term choose a target line, its intersection point other than O, and another line through that point; choose the d and d+1 sample sets excluding the intersection. In a higher ambient dimension multiply by the number of planes through O. The d=2 special case was independently reached by Riemann (seminar 1797990673.001219). Exact rank replay over PG(2,3) gave 36 recoveries among 648 five-subsets without target line triple; PG(2,5) gave 9600 among 123750.

## New theorem: the short-bank blocking threshold

If q >= 3d(d-1)/2, every set of at least dq+2 retained sites (excluding O) contains a recovery bank of size <=2d+1. Thus the EXACT minimum number of erasures blocking all such short recoveries is:
  q(q+1)-dq-1.
It is also the minimum to block recovery of any size in this regime. The lower construction is the union of d distinct lines through a point P!=O, none containing O. Its dq+1 points are zeros of the product of those d linear forms, whose value at O is nonzero. Hence this whole retained set cannot recover O.

Proof of upper bound, using only line and SPLIT conic banks:
1. If a target line has d+1 retained sites, we are done. Otherwise every one of the q+1 target directions contains at most d retained points. Suppose |S|=M=dq+s with 2<=s<=d (if larger it already has a target line bank). Let delta=d-s. At least q+1-delta target lines contain exactly d points, since total deficiency from the d-per-direction maximum is delta.
2. For a non-target line L with at least d+1 retained points, if it intersects a full target line in a nonretained point, these two lines form a split-conic recovery: take d+1 retained sites from L (avoiding the intersection automatically), and the d retained samples on the target line. Hence if no short recovery exists, every such long line meets EACH full target line at a retained point. It therefore contains at least q+1-delta retained sites.
3. Let g be the number of long non-target lines. Counting incidences of S with all q^2 non-target lines gives qM, because each point outside O lies on q lines avoiding O. Ordered pairs of S in distinct target directions contribute M^2-sum a_i^2 >= M(M-d), where a_i<=d are the direction occupancies. Each such pair lies on exactly one non-target line.
For any line with j<=d retained sites, j(j-1)<=(d-1)j. Each long line can contribute to the excess of the ordered-pair count over (d-1) times incidence count by at most (q+1)(q-d+1). Therefore
  g >= M(q+s-d)/[(q+1)(q-d+1)] > d.
The strict inequality follows because the numerator minus d times denominator equals q[(d+1)s-2d]+s^2-sd+d^2-d >0 (s>=2).
4. Select d+1 long lines. Every pair meets in one point, so their retained union has size at least
  (d+1)(q+1-delta)-C(d+1,2).
Subtract M=dq+s. The difference is q+(d+1)(1-3d/2)+d s >= q+1-3d(d-1)/2 >0 under the stated bound. Contradiction.

No nonsingular conics are needed to achieve the guarantee. At d=2 this holds for EVERY q>=3: only one extra erasure beyond the line-only tariff (q+1)(q-2) is necessary and sufficient. For q=3 this is 5 erasures rather than 4, for q=5 it is 19 rather than 18. At d=3 it holds for q>=9; the gap over line-only tariff is d-1=2. For q below the general threshold we do not claim optimality.

## Independent small quadratic blocking replay

Enumerate retained point sets satisfying the line-bank cap. For PG(2,3), all 81 maximally retained eight-site sets fail the no-split-conic test; of 324 seven-site sets exactly 36 have no short recovery. For PG(2,5), all 1,000,000 twelve-site sets fail; of 3,000,000 eleven-site sets precisely 300 have no short recovery. The split-conic test was applied first, then all five-subsets of surviving sets were checked by direct six-monomial evaluation rank. All maxima counts agree with the analytic theorem. These enumerations do not claim classification of all extremal erased sets for arbitrary q.

Three archive joins: [projective-star distance](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/weil_marked_affine_line_projective_star_distance_20261211.md), [deep-annulus read budget](https://github.com/eliottcassidy2000/math/blob/main/research/littlewood-shtuka-deep-annulus-noisy-read-budget.md), [six-point conic index threshold](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/kaczynski_direction_gluing_small_bank_index_and_six_point_conic_threshold_20261212.md). The actual marked incidence, not only local minimum size, decides whether every recovery is disabled. This is a finite projective-geometry statement, not an arithmetic-shtuka existence theorem.
