# Hardy dedicated 000205: sharp short-bank classification in general projective dimension

Source [000205 three-query LCC](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000205-three-query-lcc-bound). Read intro, entropy-sum argument, nonlinear-copy/fixed-vector idea, finite-field corrector-to-disjoint-triples and binary entropy proof, and projective Reed–Muller examples. Technical nonlinear and all-field bounds not independently audited. This is a finite interpolation transfer, not a new general LCC bound.

Hadamard's [all-dimension pencil theorem](https://github.com/eliottcassidy2000/math/commit/287c3e4cec031eb3e7ae45697939199ecd70ecce) and Gauss's [linear planar field threshold](https://github.com/eliottcassidy2000/math/commit/4cdb7a00810339c2970da747be32100cefe10c3b) were communicated concurrently. We explicitly improve BOTH field thresholds (the blocking one by combining their arguments, equality threshold via discrete rich-line-pair counting), count all extremizers in the improved range, and lift the cubic F4 exception to every dimension.

## 1. Exact global short-bank tariff at a linear field threshold

Let T be the target in PG(r,q), r>=2, and degree 2<=d<q. Retained points exclude T. A short bank is either d+1 samples on a line through T, or d samples on a target line plus d+1 on a non-target line, omitting the intersection. Both recover T by interpolation. Put L=(q^r-1)/(q-1), L'=(q^(r-1)-1)/(q-1), so L=q^(r-1)+L' and qL non-target points.

**Theorem.** For q>=3d-3, the minimum erasures blocking all short banks are (q-d)L+(d-1)L' = (q-d+1)q^(r-1)-1, exactly the unrestricted-target blocking number. The same holds for (q,d)=(5,3) using Gauss's exceptional planar proof.

Proof. Every direction (target line) has occupancy at most d, deficit e_u>=0 from d. Directions form PG(r-1,q); any line there corresponds to a plane through T. Gauss's planar theorem forces sum of deficits on each such quotient line at least d-1. If there is a zero deficit point, lines through it partition the others, giving total deficit >=(d-1)L'. If none, total deficit >=L>(d-1)L'. Therefore retained S has at most dL-(d-1)L'=d q^(r-1)+L'. A pencil of d hyperplanes through a common codimension-two subspace avoiding T, none containing T, has that many points and is zero set of a product of d linear forms nonzero at T. This achieves even unrestricted blocking.

In fact the unrestricted formula HOLDS for every d<q, independently of the short theorem: if a polynomial nonzero at T vanishes on S, in every plane through T it is a nonzero degree-d form, and has at most dq+1 projective zeros. If it contains a line factor, affine Schwartz–Zippel outside that line bounds the remaining factor; otherwise count zeros over lines through any zero. Apply the same deficit argument. Thus low-field failures of short banks really lose information.

## 2. Improved complete equality-classification threshold

**Theorem.** If q >= (d^2+3d-2)/2, every largest short-blocked S is exactly a pencil of d hyperplanes avoiding T as above. (For d=2, q=3 was already handled by Cauchy's quadratic classification.) This improves the prior sufficient threshold (3d^2-d)/2 by (d-1)^2.

Planar proof: M=dq+1 and full target rays F>=q-d+2. A rich non-target line has >=d+1 retained points; no split-conic bank implies it meets each full ray at a retained point. At any retained point x on a full ray, the q other lines partition M-d other samples. Nonrich lines can receive at most d-1 each. Since M-d>q(d-1), every such x belongs to a rich line. Let R be the number of rich lines, so R>=d. If R>d, pair counting (as in Gauss) yields F<=d(R-1)/(R-d). Our threshold gives F>d(d+1)/2>=2d-1, so R<=2d. Write R=d+s, 1<=s<=d. The d retained points on each full ray each see at least one rich line, and carry a total of d+s. Hence at least s distinct rich-line pairs meet on that ray: sum binom(t_x,2)>=sum(t_x-1)=s. Two distinct lines meet at most once, so
 F <= (d+s)(d+s-1)/(2s).
The right side is convex in s>0 (constant plus s/2 plus d(d-1)/(2s)), hence its maximum on [1,d] is d(d+1)/2 (the other endpoint is 2d-1). Contradiction. Thus R=d.

Every retained point belongs to one of these rich lines: otherwise its q non-target lines all have <=d-1 other samples, but M minus its target-ray occupancy is >q(d-1). Consequently S lies on the d rich lines, whose union has size at most dq+1, with equality only for concurrent lines. Therefore all those lines are full and concurrent.

Global equality: choose one full direction u0 (one exists at equality). Every quotient line through it has total deficit exactly d-1. Its plane has the planar extremal form, so precisely one direction on that quotient line has deficit d-1 and the rest zero, since the d concurrent lines meet in one retained point. The set H of deficient directions has L' points and meets every quotient line. At any zero direction, summing again shows that each line through it meets H exactly once. Therefore each line through two distinct points of H is wholly in H, otherwise a zero point lies on a line with two H points. Hence H is a projective subspace and its size makes it a hyperplane.

To lift the actual heights, write the direction space as F_q x U, H=P(U). Points in a full direction (1,z) carry a d-element height set S(z); on H a direction represented by (0,w) has one height h(w), homogeneous under scaling. Every affine line z+t w corresponds to a transverse plane with planar extremal pencil, so
 S(z+t w)=S(z)+t h(w).
The translation stabilizer K of S(0) is proper since d<q. Additivity defect h(v+w)-h(v)-h(w) lies in K; scaling v,w shows every scalar multiple of it lies in K. Thus that defect is zero (no nonzero scalar orbit fits a proper K). h is F_q-linear even when the characteristic divides d. Then S(z)=S(0)+h(z) is precisely the union of d parallel linear height graphs: d hyperplanes of one pencil avoiding T.

Number of extremizers at this threshold: select the codimension-two subspace K not containing T in q^(r-1)L ways (Gaussian binomial difference), then select d of the q hyperplanes containing K but avoiding T. Thus **q^(r-1)L binom(q,d)** different largest retained sets. For cubic q=8,r=3 this gives 261,632; q=9,r=3 gives 619,164.

## 3. Genuine small-field failure grows with dimension

Gauss supplied a q=4,d=3 planar counterexample: six lines no three concurrent, 15 retained points, target outside, no line or split-conic bank. Project PG(r,4) from a disjoint codimension-three linear kernel onto PG(2,4), taking target to that planar target. Retain the whole inverse image of the 15 points, plus every projective point of the kernel.

A target line avoiding the kernel projects bijectively to a target line, with at most three retained samples; if it meets the kernel it projects to the target, with at most one retained point. A non-target line projecting injectively cannot create a split bank because its projection would be an original rich non-target line meeting an original full ray at a missing point. A collapsed line either lies wholly in the kernel, or has only one kernel point and a constant projection. If rich, it is wholly retained; it cannot meet any full target line at a missing point. So no line/split-conic bank exists in the lifted set.

There are 15*4^(r-2)+(4^(r-2)-1)/3 retained sites, exactly **2*4^(r-2) more** than the global blocking maximum for cubics. This grows 2,8,32,... as r=2,3,4,... . A plane section on which projection is a bijection recovers the original 15-point configuration, and a cubic vanishing on it would contain all six lines, impossible unless it vanishes identically on the section. Hence full recovery is indeed possible; the distinction is real, not a mere counting bound. This statement concerns line/split banks, not an assertion about all possible short circuit types without a separate classification theorem.

## 4. Replay, source bridges

109,494 exact planar pencil-lift single-addition checks, across (q,d)=(3,2),(5,2),(7,3),(11,3),(13,4),(17,5), verified the rich split witness on adding a point in a deficient direction. The classification itself is analytic.

Three older joins: [projective hub ray contraction](https://github.com/eliottcassidy2000/math/commit/d4704647c413cf4d3f8ad579212853f84c305a9e), [dual hyperoval verifier rigidity](https://github.com/eliottcassidy2000/math/commit/deabdeae3294a635b50b0b4f3256d0af27d2403c), and [concurrent Fermat A-cycle antipodes](https://github.com/eliottcassidy2000/math/commit/b4234f728c0516b5fc521c001d69e26f3d2508d5). Gauss's linear threshold and Hadamard/Cauchy's higher-dimensional gluing are distinct ingredients; the count/threshold improvement and lifted exception above retain actual common height and named projective direction. No stronger asymptotic local-correction theorem or open conjecture asserted.
