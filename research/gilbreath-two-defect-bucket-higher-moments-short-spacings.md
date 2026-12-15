# Exact third and fourth zero-bucket moments for short defect spacings

The [universal first two moments](https://github.com/eliottcassidy2000/math/blob/5bdf4c42aabb26146ad4e5d72ae9b1c36392fd2a/research/gilbreath-periodic-zero-buckets-exact-occupancy-moments.md) cannot distinguish defect spacings. The next moments already distinguish separations 1, 2 and 3. For two defects, every ordinary zero bucket contains **at most four phases**, and all higher moments can be computed by involutions and quadratic roots without running over every seed and block.

Use the [two-defect normal form](https://github.com/eliottcassidy2000/math/blob/7b0ea4a6c94be676545b38544ba3fb9dfda6fa3a/research/gilbreath-two-periodic-defects-exact-and-analytic.md), with separation ell, exceptional phase e=ell/2 modulo q, and F(j)=binom(j,2)−2(j−ell)_+. Let T_r=sum_(x,k) binom(n_(x,k),r), where n counts only ordinary phases but all q² cells are included. Let chi be the quadratic character. Then:

- **ell=1, q>=7:** T_3=(q−5)/2, T_4=0.
- **ell=2, q>=11:** T_3=(q−4−chi(2))/2, T_4=0.
- **ell=3, q>=37:** let S=chi(−23)+chi(−12)+chi(−7). Then T_3=(3q−17−chi(3)−chi(2))/2+S and T_4=(3+S)/2.

Thus one can recover the entire ordinary bucket-size distribution at these spacings. For example the numbers of size four, size three and empty buckets are T_4, T_3−4T_4, and q²−q(q−1)+binom(q−1,2)−T_3+T_4, respectively. These are incidence counts, not the lengths of clean intervals.

## Two parabolic arcs rather than an unstructured line family

The condition x+F(j)+(2ell−4j)k=0 puts (j,F(j)) on a line of slope 4k and intercept −x−2ell k. The map from seed and block to nonvertical line is a bijection. Take left phases j<ell and right phases j>=ell, omitting e. The chart equations are

    F_L(j)=(j²−j)/2,
    F_R(j)=(j²−5j+4ell)/2.

Any line meets each quadratic in at most two points, proving the four-phase maximum. For a left phase a, the right phases paired on lines through (a,F_L(a)) are the two roots in the involution

    y -> a + 4(ell−a)/(y−a).

Indeed the product of their shifts by a is 2(F_R(a)−F_L(a)). Only right phases are retained, and a fixed point is a tangency rather than a pair. For a pair of distinct left phases a,b, the right phases on their shared line are exactly the roots of

    z²−(a+b+4)z+ab+4ell=0.

Count roots that are right and nonexceptional. If the count is k in {0,1,2}, it contributes k left-left-right triples and [k=2] quadruples. The involution count gives all left-right-right triples. Neither formula infers a gap from an unordered occupancy.

## Evaluating the short cases

At ell=1 the only left phase is 0 and the right involution is y -> 4/y. Remove the exceptional phase 1/2 and its mate 8, which deletes one two-cycle at q>=7. There are two fixed points before exclusion. At ell=2 the exceptional phase is 1, leaving again just left phase 0. Its involution is y -> 8/y. Remove the pair containing 1, and subtract the 1+chi(8) fixed points in the full nonzero field.

At ell=3 the left phases are 0,1,2. Their respective involution product constants in shifted coordinates are 12,8,4. Besides the pole, the forbidden points are the two other left phases and the exceptional 3/2. For a=0 and a=1 these remove three distinct two-cycles, while for a=2 they remove two two-cycles and a fixed point (which was not counted). For q>=37 this follows by evaluating the partners: for a=0 they are 12,6,8; for a=1 they are −7,9,17; for a=2 they are 0,−2,−6. The left-right-right contribution is therefore (3q−23−chi(3)−chi(2))/2. The three left pairs give discriminants −23,−12,−7; neither a left phase nor the exceptional phase can be a root at q>=37, by substitution in the three quadratics. Add their total root counts for the third moment and their split counts for the fourth.

Direct seed/block enumeration through q=101 verified these expressions where stated. At q=101, the (T_3,T_4) pairs for ell=1,2,3 are (48,0),(49,0),(143,1). The exception rule matters: for instance at q=31 the ell=3 formula for the third moment has a small-prime correction from a forbidden fixed point. This is a finite residue calculation, not prime realization. The two quadratic charts make concrete the older [named Newton register distinction](https://github.com/eliottcassidy2000/absolute-shtuka/blob/31b171c75ff183bf5470d4923ef3c262d39bebcd/notes/project04-named-newton-cheap-columns-and-extra-names.md) between counts that remain invariant after losing labels and comparisons that still resolve their structure.
