# Trefoil and winding square blocks: the Pell lift and its planar metric obstruction

2026-12-09. **PROVED:** the two specified blocks exhaust the positive consecutive-square balances with left surplus 26; each length ratio extends to infinitely many integral blocks; keeping the original rational triangle direction instead gives only finitely many. The balance chart is a polynomial Jacobian-one shear which fails to preserve both marked unit directions at any point. These are exact transfers on the given carrier, not results on the general planar Jacobian or Hadwiger–Nelson problems, or identifications of knots with number-theoretic balances.

Inheritance: [the 6/12/24 rank determinant](marked_carry_hodge_reciprocity_second_moments_20261209.md), [the consecutive-power balance rail](consecutive_power_balance_and_parity_gap_20261209.md), [the consecutive Euclid and Pell selectors](triangular_backbone_chanpak_20261116/BALANCE.md), [planar parallel shears and finite unit-distance probes](planar_five_direction_27_records_20261208.md), [contact-fold and metric obstruction](chanpak_hadwiger_planar_folds_20261122/CONTACT-FOLDS.md), [pinned Jacobian and unit hinges](chanpak_jacobian_unit_hinges_20261128/README.md), and the [Gaussian/Eisenstein exact place comparison](prior_ideas_inheritance_and_exact_bridges_20261208.md). The new chart says what exactly carries over when a square-population equation is used as an area-preserving planar update.

## 1. The exact block inverse and the full surplus-26 classification

Let the left and right lengths be \(L,R>0\), meeting at the last left integer \(m\) followed by \(m+1\). Put
\[
 D=L-R>0,\quad N=L+R,\quad P=LR,\quad x=m+\tfrac12.
\]
The two blocks have offsets \(-(j+1/2)\) and \(+(j+1/2)\) from \(x\). Summing their squared difference gives
\[
 D x^2-(D^2+2P)x + \frac{D(4D^2+12P-1)}{12}.
\]
This uses \(\sum_{j=0}^{u-1}(j+1/2)=u^2/2\) and \(\sum_{j=0}^{u-1}(j+1/2)^2=u(4u^2-1)/12\). Thus the exact two inverse tests are
\[
 N^2=D^2+4P,\qquad
 V=D x-D^2/2-P,\qquad
 (P-V)(P+V)=W_D=\frac{D^2(D^2-1)}{12}.
\]
The latter is exactly the rank determinant from the marked carry note. It is the discriminant defect **after** the first moment has selected the seam. It is not a test of \(N\) or of the half-integral \(x\); those are separate. Recover
\(L=(N+D)/2,\ R=(N-D)/2,\ x=D/2+(P+V)/D\), and first integer \(a=x+1/2-L\). The signs of \(V\) give the two possible roots, both of which must be screened.

At \(D=26\), \(W_D=195^2=38025\). Parity makes \(V\) integral for any integer seam. Take the positive factor pairs \(f\le g,\ fg=38025\) and \(P=(f+g)/2,\ |V|=(g-f)/2\). The full small-divisor list is
\(1,3,5,9,13,15,25,39,45,65,75,117,169,195\).
The only squares among \(26^2+2(f+g)\) occur at \(f=15,39\), giving \(N=76,52\). At \(f=15\) only the positive-root branch is half-integral, and is the winding block. At \(f=39\) the two pivots \(m\) are 14 and 50, but 14 makes the first entry \(-24\). Thus there are exactly the two positive balances:
\[
 \sum_{j=12}^{50}j^2=\sum_{j=51}^{63}j^2=42419,\qquad
 \sum_{j=60}^{110}j^2=\sum_{j=111}^{135}j^2=379525.
\]
In particular the two cases are not just two examples among unexamined lengths at this surplus.

If \(W_D=K^2\), the square condition for \(D^2-1\) reads \(D^2-3t^2=1\), where \(t=2K/D\). This is equivalent over positive integer \(D\), since a rational \(t\) with \(3t^2\) integral is integral. Then a primitive Pythagorean direction \((a,b,c)\) produces \(P=Kc/a,\ V=Kb/a\). Coprimality requires \(a\mid K\) for \(P\) integral. The first Pell \(D\)'s are \(2,7,26\) with \(K=1,14,195\); 26 is the first possible one for either \(a=5\) or 13, and both pass the separate block tests. The winding names here label the coprime Euclid parameters \((2,3),(6,7)\), not a claim that the square-sum graphs are torus knots.

## 2. Follow the length ratio, or follow the triangle direction: different outcomes

**Infinite at fixed length ratio.** Start from either verified seed \((L_0,R_0)\), and write \(d=L_0-R_0,\ p=L_0R_0\). Scale both lengths by \(k\), so \(D=dk,\ P=pk^2\). Taking \(Y=12V/k\) gives
\[
 Y^2-Ak^2=12d^2,\qquad A=144p^2-12d^4,\qquad
 x=dk/2+pk/d+Y/(12d).
\]
Here \(A=676^2\cdot69\) for the trefoil lengths and \(A=4^2\cdot14287893\) for the winding lengths; both are positive nonsquares (the latter factor lies strictly between \(3779^2\) and \(3780^2\), with nonsquareness all that is needed). Each has the given solution at \(k=1\). Multiplication by \((u+v\sqrt A)\) for a positive Pell unit \(u^2-Av^2=1\) transforms \((Y,k)\) by
\[
  (Y,k)\longmapsto(uY+Avk,\ vY+uk).
\]
Choose a positive power of this unit acting as the identity modulo \(24d\) on both coordinates; this exists by invertibility in the finite reduction. Then every iterate preserves \(x\bmod1\) in the displayed formula. The first entry remains positive: in the winding case \(p/d>(L_0+R_0)/2\); in the trefoil case \(Y/(12d k)>\sqrt A/(12d)>17\) exceeds the negative contribution of \(p/d-(L_0+R_0)/2=-6.5\). Thus the matrix gives actual infinite positive integral sequences at both ratios. It is area-preserving and preserves the **indefinite** form \(Y^2-Ak^2\), not the Euclidean norm.

For the \(3:1\) ratio a concrete small-coordinate version is \(L=3h,R=h\), \(V=hy\), \(3y^2-23h^2=1\), or \((3y)^2-69h^2=3\). From \((3y,h)=(108,13)\) multiply by \(7775+936\sqrt{69}\), whose norm is 1. Then \((3y,h)=(1679292,202163)\); the blocks are
\[
 178801,\ldots,785289 \quad\text{and}\quad 785290,\ldots,987452 .
\]
The first entry is \((y-h+1)/2\), the seam is \((5h+y-1)/2\), and the last is the seam plus \(h\). The parity condition follows directly from the Pell norm. This is a new square balance on the trefoil **length ratio**, not another realization of the original fixed \(5,12,13\) direction.

**Finite at fixed triangle direction.** Hold coprime leg/hypotenuse \(a,c\) fixed, but allow integral \(D\) satisfying both tests. From \(P=Dtc/(2a)\), one has
\[
 aN^2=D(aD+2ct),\qquad D^2-3t^2=1.
\]
For each prime \(\ell\nmid 2ac\) dividing \(D\), coprimality of \(D,t\) makes the second factor prime to \(\ell\), so \(v_\ell(D)\) is even. Thus \(D=s z^2\) for a squarefree \(s\) supported on \(2ac\). There are finitely many such \(s\), and each \((z,t)\) lies on the smooth affine genus-one quartic \(s^2 z^4-3t^2=1\), which has finitely many integral points by [Siegel's theorem on integral points, Silverman ch. IX](https://www.math.ens.psl.eu/~obenoist/refs/Silverman.pdf#page=283). This is finiteness, not an exhaustive computation for either direction. If one holds **both** the length ratio and direction fixed, then \(P/D^2\) is fixed by the ratio and \(t/D=2(a/c)P/D^2\) is consequently fixed; the Pell norm pins \(D\) uniquely. The two examples cannot be propagated by preserving every mark simultaneously.

### A synchronized variant

If the same positive scale \(k\) is required for both length ratios, it must satisfy \(Y_i^2=A_i k^2+12\cdot26^2\) for both distinct \(A_i\). Multiplying gives a nonsingular quartic in \(k\) with four distinct complex roots, again of genus one. Siegel therefore gives finitely many synchronized scales, even though each ratio separately has infinitely many. The known scale is 1; uniqueness is not asserted.

## 3. The planar Jacobian chart keeps area, not contacts

With \(D\) fixed, the determinant variable is
\(V=Dx-(N^2+D^2)/4\). Consequently the balance is straightened by the triangular polynomial automorphism
\[
 \Phi_D(x,y)=\left(x-\frac{y^2+D^2}{4D},\,y\right),\qquad y=N.
\]
Its determinant is 1 and its inverse adds the same polynomial. This is a literal Keller shear, not a claim about general Keller maps. On the actual integral ledger there is an integer version: for \(y=D+2R\), write \(C=2Dm\). The map
\[
 (R,C)\mapsto (R,C+D-D^2-2R(R+D))=(R,2V)
\]
is a unimodular polynomial shear preserving the congruence information when one retains the sublattice \(C\equiv0\bmod 2D\). In contrast the subsequent fold \(P=(y^2-D^2)/4\) is two-to-one on the signed domain, with derivative \(y/2\) and a branch at zero. The condition \(y>D\) selects the actual block branch. As in the older marked-cut folds, an inverse chart, a fold, and an integral lift are separate assertions.

Here is the **exact unit-distance defect** of the shear, not just its differential at a point. At source height \(y\), a marked unit direction \((u,v)\) goes to chord
\[
 \left(u-\frac{2yv+v^2}{4D},\,v\right).
\]
For \(v\ne0\) it keeps length 1 precisely on the two lines
\[
 y=-v/2 \quad\text{or}\quad y=4Du/v-v/2
\]
(which coincide if \(u=0\)). Horizontals are always preserved. Taking the actual Pythagorean directions
\[
 e_1=(1,0),\quad U=(5,12)/13,\quad W=(13,84)/85,
\]
at \(D=26\) the two sets of allowed heights for \(U,W\) are respectively
\[
 \{-6/13,\ 5D/3-6/13\},\qquad
 \{-42/85,\ 13D/21-42/85\}.
\]
They are disjoint. Thus **no base point** admits both of these marked unit chords across the balance shear, in spite of its constant determinant. The appropriate comparison is with the inherited marked metric obstruction, not with the claim that every local determinant-one inverse retains the edge graph.

The metric one can transfer is the *pulled-back* chord metric:
\[
 \|\Phi_D(x',y')-\Phi_D(x,y)\|^2
 =\big(\Delta x-\bar y\,\Delta y/(2D)\big)^2+(\Delta y)^2,
 \qquad \bar y=(y+y')/2 .
\]
This is a midpoint identity, exact even for long chords. Its unit graph is isomorphic to the usual unit graph by \(\Phi_D\); it is not the usual unit graph on the input chart. Over the rational plane the pullback likewise transfers existing rational-place colorings, because the map and its inverse are rational. It does not transfer a Gaussian or Eisenstein coloring to an unrelated Euclidean graph. No plane chromatic bound is inferred.

## 4. Three arithmetic directions certify a global polynomial isometry; two do not

For a real polynomial plane map \(F\), assume the displacement in each of \(e_1,U,W\) has length 1 **at every base point**. In each direction the coordinate difference polynomials are bounded, so are constant on the real plane. Two independent directions already force \(F\) to be affine: subtract the linear map taking them to their constant differences, and the remaining polynomial is periodic along each of two independent axes. The third direction then forces the linear part \(M\) to be orthogonal: the binary quadratic \(z^\top(M^\top M-I)z\) vanishes on three distinct projective lines, impossible unless zero. This is a finite-directions polynomial statement, complementary to the classical [Beckman–Quarles theorem](https://publicatio.bibl.u-szeged.hu/23762/1/Beckman.pdf#page=1) with its all-unit-edges hypothesis.

Two *nonorthogonal* unit directions do not suffice even with determinant 1. The affine shear \((x,y)\mapsto(x-5y/6,y)\) preserves \(e_1,U\) but sends \(W\) to \((-57,84)/85\), whose squared length is \(1+616/1445\). For a declared polynomial degree bound \(d\ge1\), the three-direction check itself admits a finite grid: for each of the three directions, the squared-length defect has degree at most \(2d-2\), so vanishing on a rectangular grid with \(2d-1\) distinct values of each coordinate forces identical vanishing. This uses the same proof principle as the earlier homogeneous Jacobian ray certificate, but it observes the metric, not the determinant.

The exact dictionary is therefore: **a square-block equality selects a seam; a Pell unit can move it while preserving an indefinite form; a polynomial shear can transport its area and its integral gate; a Euclidean unit graph needs its own metric test.** The two ratios furnish infinite arithmetic tests of the first two steps without conflating them with the latter two.
