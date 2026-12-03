# Two independent locally soluble seven-covers at parameter eleven

**PROVED using the cited rank-zero seven-part BSD theorem.** For the 5-twisted Tate curve at parameter 11, write \(\pi:A\to B\) for the quotient by the twisted marked section and \(\psi:B\to A\) for its dual. Then
\[
 \Sha(A/\mathbf Q)[7^\infty]=0,\qquad
 \Sha(B/\mathbf Q)[7^\infty]=\Sha(B/\mathbf Q)[\psi]
       \cong (\mathbf Z/7)^2.
\]
The two generators are explicit. In \(F=\mathbf Q(\sqrt5)\), take
\[
 u=(3+\sqrt5)/2,\qquad \eta=(4+\sqrt5)/(4-\sqrt5).
\]
The first gives the paired golden septics; the second records a valuation at eleven. The 48 nonzero classes give eight distinct degree-42 splitting fields for their seven-point division torsors. At any good prime with common Frobenius multiplier one, either all eight equations split or exactly one splits and the other seven remain irreducible. The associated genus-one torsors, in contrast, have points over every completion of \(\mathbf Q\). [The local-to-global construction](LOCAL.md)

## The two isogeny Selmer groups

Let \(\chi\) be the quadratic character of \(F\). The two kernels are \(A[\pi]=\mathbf F_7(\chi)\) and \(M=B[\psi]=\mu_7\otimes\chi\). The latter is the 7-torsion of the norm-one torus. Since \([F:\mathbf Q]=2\), restriction and Kummer theory identify \(H^1(\mathbf Q,M)\) with the minus eigenspace of \(F^\times/F^{\times7}\). The same argument applies over the completions, with a product of two fields at split primes. The conductor is \(230450=2\cdot5^2\cdot11\cdot419\), and the local Tamagawa numbers at these primes are \((1,2,7,1)\) for \(A\) and \((1,2,1,1)\) for \(B\). The exact minimal coefficients are given below.

At a good prime away from 7 the local isogeny image is the unramified cohomology, so each valuation must vanish modulo seven. This follows from the étale isogeny on the good models and Lang's theorem on the special fiber. At 2 and 5 there is one prime of \(F\) above each place, fixed by conjugation. Its valuation gives only a plus eigenspace. The residue unit groups have orders 3 and 4 and principal units are pro-2 and pro-5, respectively. Thus the full minus local group is zero at both primes. The real place contributes zero as well.

Both 11 and 419 split in \(F\), and both are different from 1 modulo 7. Hence at each, \(M=\mu_7\), the local cohomology has order 7 and is detected by valuation. The kernel has a single rational point. The local isogeny index
\[
 \frac{[A(\mathbf Q_q):\psi B(\mathbf Q_q)]}{\#B[\psi](\mathbf Q_q)}
 = \frac{c_q(A)}{c_q(B)}\,|\psi^*\omega_A/\omega_B|_q^{-1}
\]
uses minimal Néron differentials. The differential is a unit away from 7 because the two isogenies compose to multiplication by 7. The index is therefore 7 at 11 and 1 at 419. All classes are allowed at 11, while the valuations above 419 must vanish modulo 7. [Dokchitser and Dokchitser, local invariants under isogeny](https://arxiv.org/abs/1208.5519)

At 7 the local quadratic field is unramified. Its valuations are invariant, its residue multiplicative group has order 48 and its principal units have rank two over \(\mathbf Z_7\). The logarithm identifies their minus part modulo seventh powers with the one-dimensional trace-zero subspace of \(\mathbf F_{49}\). Thus the local cohomology has order 7. Before twisting, the point \((0,0)\) has nonzero reduction on the good model and order 7, so the forward kernel extends to an étale subgroup of order seven. Unramified twisting preserves this property. The forward differential is a unit and the dual differential has valuation one. The local kernel \(M\) has no nonidentity rational point by cyclotomic inertia, and both curves have good reduction. The index formula therefore gives the entire group of order 7 as the local image.

The Minkowski bound for \(F\) is \(\sqrt5/2<2\), so its class number is one. Only the conjugate primes above 11 can have nonzero valuations modulo seven. Their difference is represented by \(\eta\), since \(4+\sqrt5\) and \(4-\sqrt5\) have norm 11 and generate distinct primes. Removing a power of \(\eta\) and a seventh power leaves a unit. The units are generated modulo sign by \(\phi=(1+\sqrt5)/2\), and \(u=\phi^2\) generates their quotient modulo seventh powers. It has norm one, as does \(\eta\). These two independent classes satisfy every local condition just computed, giving
\[
      \operatorname{Sel}^{\psi}(B/\mathbf Q)=\langle u,\eta\rangle\cong\mathbf F_7^2 .
\]

For the forward isogeny, restriction to \(F\) instead yields an additive order-seven Galois character. It is unramified at good places away from 7. At places above the bad rational primes the residue sizes are \(4,5,11,419\), none congruent to 1 modulo 7. An abelian character of order dividing seven cannot ramify there: wild inertia has order prime to 7 in every finite quotient, and residue Frobenius acts on tame inertia by the residue size. At 7 the forward kernel is finite étale on the good model, so the pullback over each integral target point is unramified. Properness accounts for every local target point. The restricted character is thus everywhere unramified and vanishes by class number one; there is no contribution at the real places for odd-order characters. Restriction is injective since 2 is prime to 7. This gives \(\operatorname{Sel}^{\pi}(A/\mathbf Q)=0\).

## The period and absence of higher seven-power classes

**FINITE-EXACT and CITED.** The minimal models for \(A,B\), in standard \((a_1,a_2,a_3,a_4,a_6)\) order, are
\[
 (1,-1,0,-24172042,45716064116),\qquad
 (1,-1,0,-2342545792,-43638859389634).
\]
Their rational torsion groups are trivial. The first is the optimal curve Cremona 230450q1 (LMFDB 230450.q2) with Manin constant one. This curve-specific optimality and differential normalization is the external finite input used to pass from an analytic interval to an exact integer. [Cremona's optimality and Manin constant data](https://github.com/JohnCremona/ecdata/blob/master/opt_man/opt_man.230000-239999) · [LMFDB curve record](https://www.lmfdb.org/EllipticCurve/Q/230450/q/2)

Write \(\Omega_A^+\) for the least positive real period of the minimal differential. The weight-two Mellin integral and the functional equation with sign \(+1\), split at \(1/\sqrt N\), give
\[
 L(A,1)=2\sum_{n\ge1}\frac{a_n}{n}r^n,\qquad r=\exp(-2\pi/\sqrt N).
\]
The Euler factors and Hasse bounds give \(|a_n|\le d(n)\sqrt n\le2n\). The error after 1,000 coefficients is therefore at most \(4r^{1001}/(1-r)\). The verifier encloses every term using rational Taylor bounds, Machin's formula for \(\pi\), and integer square roots. Completing the square brackets the three real roots \(e_3<e_2<e_1\) of \(4x^3+b_2x^2+2b_4x+b_6\) in \((-5677,-5676),(2776,2777),(2900,2901)\). The real period is \(\pi/\operatorname{AGM}(\sqrt{e_1-e_3},\sqrt{e_1-e_2})\). Four outward-rounded arithmetic-geometric mean iterations suffice to prove
\[
 2.125<L(A,1)<2.129,\qquad 27.5<L(A,1)/\Omega_A^+<28.5.
\]
The optimal modular parametrization pulls the Néron differential back to \(\pm2\pi i f(z)\,dz\). The two rational cusps 0 and infinity map to the same point: their difference is torsion by Manin–Drinfeld, and \(A(\mathbf Q)_{\rm tors}=0\). Their winding integral is consequently a real period. The interval singles out \(L(A,1)/\Omega_A^+=28\).

The nonvanishing gives arithmetic rank zero by Gross–Zagier and Kolyvagin, also obtained by exact 2-descent in the [local calculation](LOCAL.md). The minimal discriminant is positive, so the real Néron period used in the BSD formula is \(\Omega_A=2\Omega_A^+\). At 7 the curve has good ordinary reduction, with \(a_7=-1\). Its forward isogeny character \(\chi\) is nontrivial unramified at 7 since \((5/7)=-1\), and differs both from 1 and from the ramified mod-seven cyclotomic character. These are the hypotheses of Castella–Grossi–Skinner, Theorems A and D. The rank-zero regulator is one, and their theorem gives
\[
 v_7(\#\Sha(A/\mathbf Q))=v_7\big(L(A,1)/\Omega_A\big)-v_7\Big(\prod_q c_q(A)\Big)
 =v_7(14)-v_7(14)=0 .
\]
This uses the proved seven-part formula only. [Castella, Grossi and Skinner, *Mazur's main conjecture at Eisenstein primes*, Theorem D](https://arxiv.org/pdf/2303.04373)

Since the two curves are isogenous with trivial rational torsion, \(A(\mathbf Q)=B(\mathbf Q)=0\). The isogeny Kummer sequence now identifies \(\operatorname{Sel}^{\psi}(B)\) with \(\Sha(B)[\psi]\). Any class in \(\Sha(B)[7^\infty]\) maps under \(\psi\) into \(\Sha(A)[7^\infty]=0\), and every class killed by \(\psi\) is killed by seven. This gives the asserted full primary group. It also gives \(\operatorname{Sel}_7(B/\mathbf Q)\cong\mathbf F_7^2\).

The canonical principal polarization gives an alternating, nondegenerate Cassels–Tate pairing on this finite seven-primary group. Thus \(\langle u,\eta\rangle_{\rm CT}\) has exact order seven in \(\mathbf Q/\mathbf Z\). For two vectors in the displayed basis their pairing is this value times the determinant of the two coordinate vectors. In particular every one of the eight lines is its own perpendicular, and any two distinct lines pair nontrivially. The basis determines the pairing up to a nonzero scalar by this argument; the actual scalar requires a local pairing computation. [Poonen and Stoll, *The Cassels–Tate pairing on polarized abelian varieties*](https://arxiv.org/abs/math/9911267)

## Eight septic splitting fields

For each nonzero \((i,j)\in\mathbf F_7^2\), take integer representatives and put \(v=u^i\eta^j\). The septics for the norm-one 7-division class are
\[
                 D_7(X)=v+v^{-1}\in\mathbf Q.
\]
Indeed their arguments are \(v^{1/7}\zeta_7^k\), and the trace pairs each argument with its inverse, giving the seven addresses. Taking lifts of \((i,j)\) differing by multiples of seven changes the rational polynomial, but gives an isomorphic Galois set: translate the norm-one arguments by the corresponding rational torus point. Scaling the vector by an element of \(\mathbf F_7^\times\) rescales the addresses and preserves the splitting field. For \(v=u\) and \(v=u^2\) this recovers 3 and 7. For \(v=\eta=(21+8\sqrt5)/11\) the rational right-hand side is \(42/11\).

The two Kummer generators stay independent over \(F(\zeta_7)\), because restriction is injective in degree six. Kummer theory gives all 49 translations on their two seven-sheet systems. The slope on either address set is \(\chi\,\omega\), surjective onto \(\mathbf F_7^\times\) because \(F\) and \(\mathbf Q(\zeta_7)\) are disjoint. Consequently the joint Galois image on both traces is the full group
\[
         \mathbf F_7^2\rtimes\mathbf F_7^\times,\qquad |G|=294 ,
\]
with scalar action on translations. On sheet system \((i,j)\), a translation \((s,t)\) acts by \(is+jt\). The eight lines of \(\mathbf P^1(\mathbf F_7)\) thus give eight distinct degree-42 splitting fields. Each is fixed by its annihilator translation line. Any two intersect in the common sextic multiplier field and together generate the joint extension.

Every nonzero genus-one class here has period and index exactly seven. A chosen root of its septic gives a degree-seven field by transitivity and a point of the finite division torsor there. Its image in the associated genus-one torsor is therefore a point over the same field. Conversely, restriction followed by corestriction multiplies the class by the extension degree, so every finite field of definition of a point has degree divisible by seven. This supplies an explicit minimal splitting extension for each genus-one class.

At a prime unramified in the joint extension and of good polynomial reduction, the eight cycle types are determined together. If the slope differs from one, each projection has one fixed address. For slope one and zero translation vector, all eight septics split. For slope one and a nonzero vector, exactly one of the eight linear functionals up to scalar annihilates that vector. Its septic splits completely, while each remaining seven-sheet action is a 7-cycle. By Chebotarev the densities among all rational primes are \(1/294\) for eight completely split septics and \(6/294=1/49\) for each specified unique split. The probability of a unique split, conditional on slope one, is \(48/49\). These simultaneous restrictions come from independence of the two Selmer generators; a single golden septic sees only one linear functional. [Chebotarev density theorem, Milne](https://www.jmilne.org/math/CourseNotes/CFT.pdf)

**Reproduction.** Run `gp -fq sha_check.gp` from this directory to check the models, conductor, local data, torsion, both rational intervals, and the eight simultaneous root counts at every common good reduction through 500. The modular normalization and the analytic rank-zero seven-part theorem are cited inputs.
