# A test construction for an absolute shtuka

## Status and starting point

This is a classical-point and periodic-orbit model, not a construction of the absolute shtuka category. It identifies a small piece of additive descent, constructs the local transport model with a modification, and gives independent tests for the first motivic and arithmetic applications.

In [Gestalten, Lecture IX, pp. 85–86](https://people.mpim-bonn.mpg.de/scholze/Gestalten.pdf#page=85), Scholze constructs the Berkovich-motivic Gestalt with a norm-rescaling action of the multiplicative monoid \(\mathbb R_{\ge1}\). On the characteristic-\(p\) locus, rescaling by \(p\) is identified with the identity via Frobenius; in logarithmic time the period is \(\log p\). This is genuine geometry with a flow, not yet a theory of modified equivariant bundles realizing motives. In [Lecture XIII, pp. 115–118](https://people.mpim-bonn.mpg.de/scholze/Gestalten.pdf#page=115), Conjecture 13.3 asks for a global cover by a 1-affine, 0-proper Gestalt. The Habiro construction gives a surjective chart on the equal-characteristic-zero geometric locus after reduction in the coefficients as in Proposition 13.4; Theorem 13.6 covers a complementary locus. It is the Čech nerve, not the separate realizations, that must carry comparisons. Conjecture 13.7 proposes lifting compatible metric monoids to rings after a cover. [Aoki's normed ring-stack characterization](https://arxiv.org/abs/2603.01877) is infrastructure for this project.

## 1. An ambiguity in the underlying metric monoid

**Proposition.** Normalize \(v(p)=1\) on \(\mathbb C_p\). Isometric multiplicative automorphisms of its monoid fixing all units and the marked copy of \(\mathbb Q_p\) are exactly
\[
F_\chi(x)=\chi(v(x))x,\qquad F_\chi(0)=0,\qquad
\chi\in\operatorname{Hom}(\mathbb Q/\mathbb Z,\mu_\infty).
\]
Here \(v(x)\) is read modulo \(\mathbb Z\) and \(\mu_\infty\) denotes the roots of unity in \(\mathbb C_p\).

If two nonzero elements have the same valuation, their ratio is a unit, so the factor \(F(x)/x\) depends only on \(v(x)\). Multiplicativity makes this factor a character on \(\mathbb Q\), and fixing \(p\) makes it trivial on \(\mathbb Z\), hence torsion-valued. Conversely, the displayed maps are multiplicative and bijective. Equal-valuation pairs are multiplied by the same unit; unequal-valuation pairs have distance the larger absolute value. Thus they preserve the metric.

Transport the ordinary addition through \(F_\chi\). For \(|x|<1\) the resulting addition satisfies \(1\mathbin{\oplus_\chi}x=1+\chi(v(x))^{-1}x\), because the argument on which the last \(F_\chi\) acts is a unit. Different characters therefore give distinct additions on the same literal marked monoid. These rings are isomorphic by transport; the ambiguity is in their identification on the overlap. This is not a counterexample to Scholze's proposed local existence of a lift. It rules out canonical recovery from these pointwise data alone.

**A repair in this sector.** Require the comparison to preserve all units and the chosen local Galois descent. A twist commutes with \(G_{\mathbb Q_p}\) only if every value of \(\chi\) lies in the finite group of roots of unity of \(\mathbb Q_p\), since the Galois action preserves valuation. The image of a divisible group in a finite group is trivial. The same argument works over each finite extension of \(\mathbb Q_p\). This eliminates this particular ambiguity under exactly the stated hypotheses; it does not prove uniqueness for arbitrary maps of normed ring stacks.

## 2. The additive data compress to a single germ

**Reconstruction.** On an ordinary nontrivially valued nonarchimedean field, addition is determined on the multiplicative metric monoid by its translation germ \(T(u)=1+u\) on any sufficiently small ball about zero. The image is the ball of the same radius about 1, and \(T\) is an isometry. For any \(x,y\), choose \(z\) with \(|z|\) large enough that \(x/z\) and \(y/z\) lie in the ball. Then
\[
x+y=z\,T^{-1}\!\left(T(x/z)\,
 T\!\left(\frac{y}{zT(x/z)}\right)\right).
\]
The product lies in the ball about 1 by the ultrametric inequality. In an actual field, the two factors successively add \(x\) and \(y\) to \(z\); applying \(T^{-1}\) removes \(z\). This proves that multiplicative isometries preserving just this germ preserve addition on the whole field.

**An intrinsic test.** On a complete nontrivially valued ultrametric multiplicative group with zero, let \(T\) be an isometry between these two balls, carrying 0 to 1. Form the translations at infinity \(A_x(z)=zT(x/z)\) for \(|z|\) sufficiently large. A sufficient test is that the \(A_x\) form an abelian subgroup of germs under composition, and \(A_1A_u=A_{T(u)}\) for \(u\) in the chart. Pull the group law back via the injective map \(x\mapsto A_x\). Multiplication distributes because conjugation by scaling \(z\mapsto bz\) takes \(A_x\) to \(A_{bx}\). The reconstructed metric agrees with the old one: \(d(A_x(z),A_y(z))=d(x,y)\) by isometry and scaling; composing with \(A_{x-y}\) realizes that same distance as \(|x-y|\). The second condition identifies the reconstructed translation with \(T\) itself. Both tests are necessary for an actual field, so this gives a pointwise criterion without presupposing addition.

**Descent target.** Where a chart already has addition, two multiplicative isometries can be checked against \(T\) rather than against arbitrary binary sums. On a sheaf where sufficiently large scales exist locally, the same argument applies on overlaps after localizing. The concrete next problem is to descend this near-one translation through an explicit Habiro overlap and show that the resulting structure is cohomologically suited to the Gestalten cover. The \(\mathbb C_p\) twists are a test case for whether one retained enough data on the overlap.

## 3. Rank one on a prime orbit: return maps with jumps

[Shtukas at one prime](https://www.sas.rochester.edu/mth/sites/doug-ravenel/otherpapers/scholze-berkeley.pdf) have Frobenius isomorphisms away from prescribed legs, not necessarily lattice-preserving Frobenius. The following ordinary circle model isolates the distinction. Let \(L=\log p\), \(x\in\mathbb R/L\mathbb Z\), and choose a section \(0\le\theta(x)<L\). A meromorphic return \(F=\varpi^m u\) on a line over the fraction field of a DVR, with \(u\) a unit, produces transport \(F^{n(t,x)}\), where
\[
n(t,x)=\frac{t+\theta(x)-\theta(x+t)}{L}\in\mathbb Z.
\]
The cocycle law follows immediately and the lattice returns with modification index \(m\). A bounded local lattice modification is recorded at a transversal, not inserted as an ordinary continuous integral order at all intermediate times. This is a toy model, not yet an internal Gestalten construction.

In fact every integer return cocycle on this orbit has that jump form up to change of trivialization. Write \(m=c(L,0)\) and \(f(x)=c(\theta(x),0)\). The cocycle law gives
\[
c(t,x)=m\,n(t,x)+f(x+t)-f(x).
\]
This verifies that the period index survives changing the section. A jointly continuous integer-valued cocycle would vanish, because the parameter space is connected. At a fixed valuation the same obstruction is algebraic: an additive map from \(\mathbb R_{\ge0}\) to \(\mathbb Z\) vanishes by divisibility. Likewise a continuous action on a constant finite coefficient fibre cannot realize nontrivial prime holonomy. The way around both obstructions is the return groupoid, with modifications distinguished from ordinary transport.

For higher rank, keep the generic transport and the two lattices, not just determinant order: \(\operatorname{diag}(\varpi,\varpi^{-1})\) and the identity have equal determinant order but different relative position. The proposed global object is therefore a compatible family of locally finite-rank realizations over a flow-stable cover and its Čech nerve, with a generic cocycle and bounded lattice modifications at local legs. The conditions to establish are effective descent, independence of the cover, and a motive-to-shtuka realization that matches local shtukas, not just their determinant orders.

## 4. A finite Artin test for the global comparisons

Local comparisons on finitely many charts do not characterize the global object. For a finite set of primes \(S\), take \(M\) divisible by 4 and by all primes in \(S\), and set \(d=M^2+1\). It is positive and nonsquare. It is a square in every \(\mathbb Q_p\) with \(p\in S\): for odd \(p\) use the simple root near 1 and for \(p=2\) use \(d\equiv1\bmod 8\). The nontrivial quadratic character of \(\mathbb Q(\sqrt d)\) therefore looks trivial on all those charts, including the real one. This does not contradict global descent: it identifies why separate local isomorphism classes cannot replace the overlaps.

A concrete first test is the sign summand of \(\mathbb Q(i)/\mathbb Q\). In the ordinary étale model the Čech nerve of this cover has components indexed by tuples in \(C_2\), and the nontrivial comparison is multiplication by \(-1\). Its shtuka analogue should recover that comparison from the overlap itself, return \(+1\) at primes \(1\bmod4\) and \(-1\) at primes \(3\bmod4\), have zero inertia invariants and conductor exponent 2 at the ramified prime 2, and give odd real conjugation and the archimedean factor \(\Gamma_{\mathbb R}(s+1)\). Those are acceptance tests, not a claim that the Habiro Čech nerve has been computed. The \(p=2\) test is intentional: it must not be silently removed by a rational or odd-primary construction.

The smooth flat-bundle version of the finite-orbit model already computes the unramified prime contribution. Choose the convention that positive transport around the orbit has matrix \(F_p\). The smeared translation trace on its circle is \(L\sum_{n\in\mathbb Z}\operatorname{tr}(F_p^n)\delta_{nL}\): on the kernel diagonal the translation must make an integral number of turns, and integration round the orbit contributes \(L\). Its positive-time Laplace transform is \(-L_p'(s)/L_p(s)\) for \(L_p(s)=\det(1-p^{-s}F_p)^{-1}\), in the half-plane of convergence. This is a local calculation in the spirit of [Deninger's determinant program](https://empslocal.ex.ac.uk/people/staff/mrwatkin/zeta/deninger3.pdf). It does not supply a global trace formula or the term at infinity.

## 5. The two arithmetic gates are separate theorems

**Effective abc / Vojta test.** Let \(a+b=c\) be coprime positive integers. Pull \(D=\{0,1,\infty\}\) back along \(a/c\) on the projective line. At each prime the multiplicity is \(v_p(abc)\); the truncated counting term is \(\sum_{p\mid abc}\log p\). With the sup metric, the height for \(K_{\mathbb P^1}(D)\cong\mathcal O(1)\) is \(\log c\). Even perfect bookkeeping here does not compare these two quantities. Locally a contact of depth \(m\) gives \(R/(\varpi^m)\), whose length is \(m\) and whose class is \(m[R/(\varpi)]\) in the finite-length Grothendieck group. Truncation gives 1 for every \(m>0\), so it cannot be obtained as an additive Euler or determinant invariant of that module. One can read it from ordinary special-fibre dimension; doing so loses the higher jets. An effective Stepanov-style argument would have to prove a nonvanishing and quantitative size estimate for the **same** global witness while exploiting that distinction, rather than assuming truncation and effectivity follow from the six functors.

**Extended RH test.** A prime-and-infinity trace formula identifying a global spectrum is not yet positivity. A simple example: \(\operatorname{diag}(1/2+a,1/2-a)\) with real \(a\ne0\), paired by the form with matrix \(\left(\begin{smallmatrix}0&1\\1&0\end{smallmatrix}\right)\), satisfies the formal adjoint symmetry for the involution \(s\leftrightarrow1-s\) with this indefinite form, yet both eigenvalues are off the line. A positive Hermitian pairing with generator \(D^*=1-D\) on the relevant spectrum would force the line. Establishing that positivity and identifying the completed L-function are separate achievements.

**Next executable mathematical target:** compute one overlap with its marked near-one translation and recover the Čech comparison for the quadratic sign object, including the prime 2 and the real place. If it works, it gives a genuine finite global benchmark; if the overlap still admits a twist, it identifies exactly which extra descent data are absent.
