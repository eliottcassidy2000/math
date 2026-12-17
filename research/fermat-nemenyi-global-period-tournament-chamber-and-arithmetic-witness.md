# Global period filtration of tournament chambers: braid, tensor, and Neményi

## Archive-first connection

This continues the owner's December 17 discussion of Braided Glyphic Algebra and Arithmetic Tensor Geometry, rather than deducing mathematics from an image. The exact title of the first subject was not located in the indexed archive; useful antecedents are operational.

- [September–December archive concordance](https://github.com/eliottcassidy2000/math/commit/9e80479a63eb1125f6281ed376091a21845a35f1): finite étale Hurwitz braids, squarefree CRT, common named matrix index, and independent integral seam costs.
- [November 12 fixed-net stress sampling](https://github.com/eliottcassidy2000/math/blob/0a4cce3926a345f2fa176507ebb5610d5fade7d0/05-knowledge/results/five_stress_connection_atlas_20261112/SAMPLING.md): rank-two comparator and local central-arrangement count. The new question is what happens to the entire named chamber family after imposing actual global period constraints.
- [December 8 Mac Lane comparison](https://github.com/eliottcassidy2000/math/commit/59c1381527ac1a07041fa374b896c88f038ee2f0): the four marked flip spans and three shared names flatten into one record along both pentagon routes.
- [Six-operations/base-change audit](https://github.com/eliottcassidy2000/math/commit/0a4cce3926a345f2fa176507ebb5610d5fade7d0): collapsing a common triangle-order port changes 5 actual records to 9 even while the pentagon remains associative.
- [Five-site stress circuit](https://github.com/eliottcassidy2000/math/commit/c1d31829c29f8901b10b830416f7bf49e7a48747): local four-dimensional amplitude space has a sharp five-site obstruction, separate from scalar chart holonomy.
- [Global dimension pairs](https://github.com/eliottcassidy2000/math/commit/15df207503f2acea80f1f03cbb1e5332e05f0b2c), [three independent pressure periods](https://github.com/eliottcassidy2000/math/commit/55323e9ec797480056f27359de1d94a88b983b16), and [stress/rotation/displacement periods](https://github.com/eliottcassidy2000/math/commit/9317bf96866c71214e4629f78230f3f4ec2e1e6c): genuine period equations on an actual fixed-net field.
- [Conductor boundary digit](https://github.com/eliottcassidy2000/math/commit/8b99d7820f00b56ab856cfd1e1ccdb5363288300) and [hidden associator under refinement](https://github.com/eliottcassidy2000/math/commit/83298600e071ee30bf4ba5b1c78fffcd68536fec): coherent paths can forget an entire common arithmetic digit; categorical cohomology is a separate register.
- [Contained saturation vs tensor cut rank](https://github.com/eliottcassidy2000/absolute-shtuka/commit/550f4379103980a08c08392c88f54a4c257cf6f1): another concrete reason not to replace simultaneous arithmetic conditions by pair contractions.

Classical coherence source: [Mac Lane 1963](https://www.mscs.dal.ca/~selinger/papers/papers/graphical-bib/public/MacLane-natural-associativity-and-commutativity-1963.pdf). We use the self-contained archived Neményi model and its derived period equations, not a claim about arbitrary elastic boundary conditions.

## 1. Exact global chamber filtration

Write q(z)=h(z)lambda(z) with lambda=A|z|²+Bz+conj(B)conj(z)+C, A,C real, B complex. Let V=R^4 of the amplitude coefficients; the additive pressure parameter is invisible. Put W_s, W_r, W_d for the nested real linear subspaces of amplitudes permitting respectively single-valued stress, stress plus infinitesimal rotation, and single-valued displacement. These are kernels of the period maps in the cited note. Put W_0=V and d_j=dim W_j.

Fix n positive sample numbers (distinct sites, not necessarily on an ordered curve) where h is nonzero and all pairs are nonparallel. The actual tournament comparator is sign Im(conj(q_i)q_j); relative to the fixed base tournament it is the cut with vertex signs sign lambda_i. Global simultaneous reversal produces the same cut, and no other equality of labelled cuts is possible.

For ANY fixed nonzero W⊂V of dimension d, and generic sample sites in a connected open domain, the number of **labelled** tournaments supported by W is exactly

C(n,d)=sum_{i=0}^{d-1} binom(n-1,i), and C(n,0)=0.

This holds simultaneously for the four nested W's. In fact the evaluation functionals on W span W*: a nonzero amplitude polynomial cannot vanish on an open set. For each specified subset of d sites, their evaluation determinant is an analytic polynomial not identically zero (select independent evaluations recursively). Its zero set has empty interior. Finitely many such tests can be avoided simultaneously. When n<d use independence up to n. The nonparallel h tests are also open dense on a connected domain whenever h is nonconstant holomorphic. Thus generic sites give a central arrangement in general position. Adding a hyperplane adds the regions in its restriction, giving 2 sum binom(n-1,i) sign regions by induction, then divide by two. For non-generic sites the same formula is an upper bound. In particular the exact difference C(n,d_j)-C(n,d_{j+1}) counts strict labelled cuts lost at a chosen level on the same generic sites; it is not a count of tournament isomorphism classes.

At seven sites, d=4,3,2,1,0 give 42,22,7,1,0. At five sites they give 15,11,5,1,0. These are nested sets of *realizable labelled cut orientations*, not path counts or the five associahedral bracketings.

The corresponding local recognition rule is stronger than a count. For a proposed cut with signs s_i, strict feasibility on W means there exists theta with s_i E_i(theta)>0 for all i. By strict separation this fails iff zero is in the convex hull of s_i E_i in W*. Hence a bad cut has a certificate of at most d+1 sites. For generic d+1 sites the unique minimal dependence forbids exactly one antipodal pair of sign words. No graph of fewer than d edge reads can recognize this bad cut against all good cuts on those sites (also adaptively): the read graph is disconnected, allowing a non-global flip of a component without changing any read. Every other sign pair is good. Conversely d spanning-tree edge reads recover the entire cut on the certificate. Thus the sharp worst-case bad-cut certificate is d+1 sites/d edges. This assumes the candidate is already in the base cut orbit; otherwise a triangle can reject its cut parity first. With arbitrary n, the d-edge statement is a certificate bound, not a universal search budget.

## 2. Actual global charts attaining the dimension loss

The proof is especially transparent on an outer disk punctured by disjoint radius-delta closed disks at 0,1,2, using only the first r indicated poles. Let Z=z+epsilon H(z), h=(Z')². Choose positive rational epsilon small compared with delta²/(sum |c_i|); direct difference of fractions makes Z injective and its derivative nonzero. The h is nonconstant. Use these fixtures:
r=0: Z=z²/2 in a disk in the first quadrant;
r=1: H=i/z;
r=2: H=1/z+i/(z-1);
r=3: H=1/z+1/(z-1)+i/(z-2).

For moments R_i=Res_i h, S_i=Res_i zh, V_i=Res_i z²h, the earlier global period note gives stress Im(A S+conj(B)R)=0, rotation A S+conj(B)R=0, and then displacement kappa(A V+conj(B)S)-conj(B S+C R)=0, kappa=(2alpha+beta)/beta>1.

r=1: R=V=0 and S=-2i epsilon. Stress and rotation force A=0. Displacement forces B=0 since kappa>1 (indeed S is imaginary, so the conjugate S sign reverses); C survives. Thus amplitude dimensions (4,3,3,1).
r=2: residues R=(4i,-4i)epsilon², sum S=-2epsilon(1+i). Stress forces A=0 and Re B=0. Rotation then forces B=0. Displacement forces C=0 since R≠0. Dimensions (4,2,1,0).
r=3: R/epsilon²=(4+i/2,-4+4i,-9i/2), sum S=-2epsilon(2+i). The real stress period determinant is -36epsilon^5, as proved in the earlier three-hole note. So stress already forces A=B=0; displacement then forces C=0. Dimensions (4,1,1,0).
r=0: simply connected and no periods, dimensions (4,4,4,4).

The resulting sharp seven-site filtration is respectively
42→42→42→42,
42→22→22→1,
42→7→1→0,
42→1→1→0.
A zero last number means no nondegenerate stress comparator with global displacement within that family. The trivial hydrostatic field remains available but yields ties. The fixtures do not require endpoints to be everywhere nonisotropic; demanding that stronger condition would collapse the sign-cut family on a connected domain.

## 3. The arithmetic tensor witness is different from a binary read

When the joint period conditions and site evaluations have rational coefficients (the rational fixtures above have this property at rational sites after removing common factors), choose an integral matrix K whose columns form a rational basis of W. Let M≥1 bound the entries of E K after clearing positive denominators rowwise. If a strict cut is feasible then it admits an integral coordinate witness x in that basis with

|x_j| ≤ d! M^(d-1),     s_i (EK)_i x ≥ 1,

where EK here means the row-cleared matrix. Proof: rescale a strict witness into the polyhedron s_i (EK)_i y≥1; if the rows span the dual, the polyhedron is pointed and has a vertex. Choose d independent active rows, solve the square system R y=1 and multiply by |det R|. Cramer's determinants with one column of ones bound each coordinate by d! M^(d-1); all inequalities become ≥|det R|≥1. This does not claim an optimum height. A pointed polyhedron vertex can also be found by moving along null directions of active rows until another constraint binds; at least one direction reaches a new bound because the full rows span. If n<d restrict first to a rational complement of the evaluation kernel and use the effective dimension instead.

This is a finite simultaneous real/integ­er witness, not the general Arithmetic Tensor Geometry two-error theorem: the named middle variable x is shared by every row, the period constraints have been imposed before contraction, and integrality here means one common coefficient lift. Independent row choices can fit every subcritical chart yet violate a circuit at d+1. A tensor contraction that forgets the witness cannot certify that the *actual* field lies in W: every strict chamber containing a global coefficient also contains arbitrarily close nonglobal coefficients whenever W is proper. Consequently no number of tournament edge reads alone can certify actual zero pressure/rotation/displacement periods, even if every observed cut is realizable by some global field.

## 4. The underlying dictionary and three remote archive routes

Braided transport: preserve the marked factorization, not just the product. Mac Lane: reassociation of those records strictly preserves the joint constraint, but is no license to alter or omit it. Isothermal periods: restrict one actual coefficient carrier before every chart observation. Arithmetic tensor geometry: shared-index elimination needs the same carrier, integer basis, and magnitude/precision receipt; an existence classifier has strictly less information than the lift. Tournament: cut realization reads the sign shadow, with d+1 the sharp minimal stress-circuit size and d the sharp local edge certificate. These are distinct compatible operations.

Separate routes beyond the immediate archive: (i) the [Gilbreath monotone hypergraph read law](https://github.com/eliottcassidy2000/math/commit/437b0c6ccb813f82092d06d07fc864cb01c360d3) distinguishes a witness certificate from a full adaptive detector; (ii) the [cyclotomic fixed cubic](https://github.com/eliottcassidy2000/math/commit/f2caba244f9f9a33a848d2ef8a15634274c28249) similarly insists on one common integral receipt rather than separate residue feasibility; (iii) the [spherical hypergraph refinement](https://github.com/eliottcassidy2000/math/commit/ba8f1aa01a1c906227b4c569f6c628ba8abb3659) separates exact projection from an equivariant section. Each has a different carrier and no cross-problem proof follows from the shared numbers. Candidate absolute-shtuka test: actual global period-like equations must survive the comparison before reduction, not merely coherent local rebracketings. The unpublished definition is not recovered here.
