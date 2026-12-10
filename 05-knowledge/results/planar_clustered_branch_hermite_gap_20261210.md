# Colliding planar directions separate free and fixed parameters by an exact Hermite gap

**PROVED**, integral formal local geometry. The [transverse full branch-bank theorem](planar_unparameterized_full_branch_bank_straightening_20261210.md) could prescribe all normal values at no extra cost after matching the radial profile. The [pinned-rank census](planar_pinned_mixed_characteristic_exact_rank_census_20261210.md) likewise has a full normal register when reductions are distinct. When the slopes meet modulo \(p\), normal repair can cost strictly more than the radial test, even at a weight prime to \(p\), with no mixed-characteristic torsion needed.

Let \(\mathcal O\) be a \(p\)-adic DVR, \(r\ge2\), \(p>2r\), and let \(d\ne0\) belong to the maximal ideal. Mark the two axes and the \(r\) lines with slopes \(t_i=t+d u_i\), where \(t\) is a unit and the \(u_i\in\mathcal O\) have pairwise distinct residues. Let \(N\ge2r+1\) be prime to \(p\). The profiles are perturbations in degree \(N-1\) of the form \(y=t_i x+c_i x^{N-1}\).

- The image of free-parameter straightening for the leading jet by maps flat in lower nonlinear weights has elementary divisors \(1,d,\ldots,d^{r-1}\), up to units.
- The fixed-\(x\) image has elementary divisors \(1,d^{r+1},d^{r+2},\ldots,d^{2r-1}\). It is the exact fixed-\(x\) coefficient test at weight \(N\) for full profiles, regardless of lower weights.
- There exist full branch banks admitting an exact unparameterized straightening but admitting no fixed-\(x\) one. Therefore the parameter-preserving conclusion of the transverse result does not carry over to this cluster.

These are image lattices over \(\mathcal O\), not the pinned-rank count over a finite quotient with only congruence conditions on the normal data.

## 1. Converting the radial and normal tests to polynomials

Use mixed coordinates \(y=z+A(x,z)\), \(X=x+B(x,z)\), \(Y=z\). The determinant-one condition is the closedness of \(A\,dx+B\,dz\); preservation of the two axes as sets imposes \(A(x,0)=B(0,z)=0\). At weight \(N\) define the radial polynomial
\[
 C(w)=A(1,w)+w B(1,w).
\]
Closedness and homogeneity give \(C'(w)=N B(1,w)\): in differentiating, replace \(\partial_zA\) by \(\partial_xB=(N-1)B-w\partial_zB\) on \(x=1\). Since \(N\) is a unit, \(C\) ranges over all polynomials of degree at most \(N-1\) with \(C(0)=0\), via the potential \(x^N C(z/x)/N\). None of its terms are pure. The free leading shift is \(C(t_i)=c_i\), since on the target line \(z=t_i X\) the source discrepancy \(y-t_i x\) equals \(A+t_iB\) to leading order. For the exact fixed-\(x\) profile the desired restrictions are \(A(x,t_i x)=g_i(x)-t_i x\), \(B(x,t_i x)=0\). They are degreewise linear even for arbitrary profiles, and add \(C'(t_i)=0\) in the given weight.

For the free test write \(C(w)=w S(w)\) and divide each output row by the unit \(t_i\). Reduce \(S\) modulo \(\prod_i(w-t_i)\) and expand the remainder in powers of \(w-t\); the evaluation matrix is the unit Vandermonde on the \(u_i\) times \(\operatorname{diag}(1,d,\ldots,d^{r-1})\).

## 2. Fixed-\(x\) costs

Reduce \(C\) modulo the monic \(\prod_i(w-t_i)^2\). This does not change its values or first derivatives at the \(t_i\), and gives a remainder \(H\) of degree at most \(2r-1\). Conversely every such \(H\) can be repaired to \(C(0)=0\) by adding a constant multiple of that squared product, since its value at 0 is a unit and \(2r\le N-1\). Thus there is no pure-axis condition left in the small Hermite problem.

The exact equations \(H'(t_i)=0\) imply
\[
 H'(w)=\prod_{i=1}^{r}(w-t_i)\sum_{j=0}^{r-2}s_j(w-t)^j.
\]
Indeed the monic linear factors divide successively, using that \(\mathcal O\) is a domain and the \(t_i\) are distinct. Conversely these are all possible derivatives: every primitive in degree at most \(2r-1\) can be divided by its degree over \(\mathcal O\). Set \(P(u)=\prod_i(u-u_i)\). Subtract the first output value from each of the other rows. Integration and \(w=t+du\) give
\[
 H(t_i)-H(t_1)=\sum_{j=0}^{r-2}
       d^{r+j+1}s_j\int_{u_1}^{u_i} P(u)u^j\,du,\qquad 2\le i\le r.
\]
The moment matrix in this equation is invertible modulo the maximal ideal. A vector in its kernel would give a polynomial of degree at most \(2r-1\), normalized to vanish at \(u_1\), with value and first derivative both zero at each of the \(r\) distinct reductions. Such a polynomial has at least \(2r\) roots counted with multiplicity and must be zero; its derivative then forces the vector to vanish. This gives the claimed elementary divisors; the first value is freely adjustable by a constant in \(H\). In particular when *all* nonlinear coefficients of a target profile are supported in weights \(N\ge2r+1\) prime to \(p\), these exact lattices characterize full fixed-\(x\) straightening: prescribe the closed mixed form separately in each occupied degree and use zero forms elsewhere.

## 3. Two concrete obstructions

An explicit full unparameterized witness is the mixed potential \(x^{N-1}z/N\). It yields
\[
 X=x+x^{N-1}/N,\quad Y=z,\quad
 y=z(1+(N-1)x^{N-2}/N).
\]
Pulling back the exact lines \(Y=t_i X\) gives a bank with leading coefficient \(c_i=t_i\). Its pairwise differences have ideal \(d\mathcal O\), whereas an exact fixed-\(x\) map would force all differences into \(d^{r+1}\mathcal O\). This is a full example, not just a leading-jet mismatch for one proposed map.

The higher-bank obstruction is also genuinely joint. At \(r=3,p=7,d=7\), with \(u=(0,1,2)\) and \(t=1\), the moment rows are \((1/4,7/60)\) and \((0,-4/15)\), with determinant \(-1/15\), a unit. A monomial perturbation with coefficient vector \((0,0,7^3)\) at weight \(N=8\) passes the exact fixed-\(x\) test for every pair of extra lines (each pair costs only \(d^3\)); it fails the all-three test because \(7^4\) must divide every output difference. The two axes are kept in each test.

## 4. The full finite-depth evaluation and lift tree

Let \(e=v_{\mathcal O}(d)\), with \(v_{\mathcal O}\) normalized to give a uniformizer \(\pi\) valuation \(1\). The full radial-and-normal evaluation
\[
 C\longmapsto (C(t_i),C'(t_i))_{i=1}^{r}
\]
has the exact multiset of elementary exponent slots
\[
 {\mathcal H}=\{0,e,\ldots,(r-1)e\}
           \ \sqcup\ \{0,(r+1)e,\ldots,(2r-1)e\}.
\]
At weight \(N\) this is also the Smith profile for both coefficient restrictions: the transformation from \((C,C')\) to \((A,B)\) at each node has unit determinant up to the factor \(N\), a unit.

For the proof use the Hermite remainder \(H\) of §2. Divide the derivative by \(\prod_i(w-t_i)\) to obtain
\[
 H'(w)=R(w)+\prod_i(w-t_i)S(w),\qquad \deg R<r,\quad \deg S\le r-2.
\]
The coordinates \(H(t_1)\), \(R\) and \(S\) are freely and independently integral: use polynomial division and integrate with constants fixed by \(H(t_1)\). The derivative values are the evaluations of \(R\), giving the first list of exponents by Vandermonde. Moreover, the contribution of \(R\) to the value differences is an integral linear function of those *derivative values*, with no division by \(d\). Indeed if \(R(t+du)=\sum_{j=0}^{r-1}v_j u^j\), then the vector of \(v_j\) is recovered from the derivative values by the inverse **unit** Vandermonde on the \(u_i\); the contribution to a value difference is \(d\sum_j v_j\int_{u_1}^{u_i}u^jdu\), and all denominators are units. Subtract this integral linear function as a row operation. The remaining block has precisely the second list of exponents by §2. The unmarked source directions contribute only a free kernel. As a control, the sum of the exponents is \(2r(r-1)e\), the valuation of the fourth power of the ordinary slope Vandermonde determinant.

In particular prescribing zero normal value only **modulo \(\pi^k\)** does not enlarge the fixed-\(x\) radial image beyond reduction of the integral stationary-value lattice: the entire \(R\)-contribution vanishes modulo \(\pi^k\). This works at every \(k\) under the single-shell assumptions. Nonuniform distance scales do not have this same unit Vandermonde step.

For residue-field size \(Q<\infty\), there are
\[
 Q^{k(N-1-2r)+\sum_{h\in{\mathcal H}}\min(k,h)}
\]
weight-\(N\) flat mixed closed profiles pinned to zero in both registers modulo \(\pi^k\). More generally the number of these pinned choices at depth \(k\) that extend to any fixed depth \(\ell\ge k\) is
\[
 Q^{k(N-1-2r)+\sum_{h\in{\mathcal H}}\max(0,\, k-\max(0,\ell-h))}.
\]
Indeed a coordinate \(z\bmod\pi^k\) in slot \(h\) extends iff it admits a representative divisible by \(\pi^{\max(0,\ell-h)}\); when that exponent is at least \(k\), only the zero class extends. A nonzero class of valuation \(a<k\) first fails at precision \(\ell=h+a+1\), whenever it is already pinned at the given starting precision. This is the collision-driven analog of the [transverse mixed-characteristic lift tree](planar_pinned_mixed_characteristic_exact_rank_census_20261210.md); here the weight is a unit, and the losses come from the slope geometry instead.

## 5. A local–global distinction for a fixed parameter

For integral graphs with integer slopes, fixed-\(x\) straightening to the corresponding lines, preserving the axes individually and with identity linear part, has **no local–global defect**. This assertion need not assume a single shell, primality of the weight, or transversality of reductions. Indeed the mixed-coordinate problem at each nonlinear weight is an integer linear system: impose closedness, the two vanishing pure-axis restrictions, and the two entries of the prescribed profile at each target line. Its right hand side is in the integer column lattice iff it is in that lattice over every \(\mathbb Z_p\), by the ordinary integer Smith normal form, including its zero rows. Coefficientwise solutions assemble to one integral closed form, and the mixed-coordinate formal inversion uses only a unit leading coefficient. Necessity of local solvability is immediate. Solvability modulo every prime power suffices as well, either by the same Smith test weight by weight or by compactness at each weight.

This does not contradict the [integral comparison with moving parameters](planar_crossing_integral_orbits_local_global_sign_defect_20261210.md). That comparison allows an independent local choice of a discrete linear sign. The fixed-\(x\)-to-lines test has removed this choice before forming the linear systems; the argument does not cover arbitrary source and target curved banks at once.

## 6. The clustered probe code need not be Reed–Solomon

For \(0\le a\le2r-1\), look at reports \(c_i=d^a w_i\) modulo \(\pi^{ae+1}\), with \(w_i\) in the residue field. The fixed-\(x\) admissibility code is exactly
\[
 {\cal C}_a=\{(W(\bar u_i))_i:\ \deg W\le a,\quad
                           W'(\bar u_i)=0\ (1\le i\le r)\}.
\]
This is a stationary Hermite code, not an ordinary evaluation code of dimension \(a+1\). Its dimension is \(1+\max(0,a-r)\): the derivative must be a multiple of \(\prod_i(u-\bar u_i)\); integration is invertible modulo constants in the stated degree range. Evaluation on these stationary polynomials is injective because a vanishing word would give \(r\) double roots.

For necessity use the exact-stationarity reduction of §4 to replace the congruence solution by an integral stationary polynomial with the same value reports modulo \(\pi^{ae+1}\). Take its remainder \(H\) in the small Hermite problem. The polynomial \(d^{-a}H(t+du)\) has integral coefficients: its values at the \(u_i\) are integral, its derivatives there vanish, and Hermite interpolation at distinct residue nodes is invertible over \(\mathcal O\) (its reduction is injective by the double-root argument). Coefficients of \(u^j\) with \(j>a\) are divisible by \(\pi\), since \(H(w)\) was integral. Thus reduction belongs to the displayed code. Conversely lift \(W\) to a polynomial stationary at the actual \(u_i\) of the same degree bound by integrating \(\prod_i(u-u_i)S(u)\) and choosing the constant, using any lift of the residue quotient \(S\). Then \(d^a\widetilde W((w-t)/d)\) is integral, gives the desired reports, and is stationary. The pure-value repair at \(w=0\) from §2 supplies an allowed \(C\).

With \(r\ge3\), choose \(a=2r-3\). **Every proper subbank passes for every word**: a subbank of size \(s\ge2\) has largest stationary-image exponent at most \((2s-1)e\le ae\) and therefore contains the whole scaled register; one node is always free. Yet **every single nonzero corrupted digit fails for the full bank**: a polynomial realizing such a word would have a double root at the other \(r-1\) nodes, exceeding degree \(2r-3\). More generally the distance of \({\cal C}_a\) is at least \(r-\lfloor a/2\rfloor\), since each zero position is a double root. This gives a genuinely all-branch probe for fixed-\(x\) in the single collision shell. It is separate from the transverse unparameterized probe at a nonunit weight.

The distance need not reach the Singleton bound. At \(p=11,r=4\) take the residue nodes \(1,-1,3,-3\) and \(a=5\). The stationary degree-five polynomial
\[
 W(u)=u^5/5-10u^3/3+9u
\]
has derivative \((u^2-1)(u^2-9)\) and reports \((0,0,1,-1)\) modulo 11. These values follow by substitution using \(3^{-1}=4\) and \(5^{-1}=9\) in \(\mathbb F_{11}\). The code has dimension two and distance exactly two, not three. Thus all single errors are detected, but one error need not be uniquely correctable. The Hermite code is a different mechanism from the Reed–Solomon code coming from the [transverse mixed radial ladder](planar_unparameterized_first_jet_smith_ladder_20261210.md).

**Next tests:** characterize when a stationary probe code is MDS, compute profiles for more than one slope-distance shell, and determine how collision slots interact with absolute closedness when \(p\mid N\). These fixed-\(x\) codes do not classify comparison between two arbitrary curved banks, where the shared reparameterization can matter even for transverse slopes.
