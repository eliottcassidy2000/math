# Digit-square basins and a centered \(F=U+S\) shape test for RH

**PROVED:** an exact alternative RH sign criterion whose only discrete input before continuous centering is the balanced divisor class \(F=U+S\); the same criterion can be tested on any one fixed scaled-prime family. **No new proof of RH.** The original [three outgoing prime-knot signs](rh_torus_outgoing_prime_knots_20261208/README.md), with \(0.003\sqrt X\) eventual margin for its \(2\times2\) output, already follow from the verified RH theorem as used in that note. The sign obtained here is a different arithmetic statistic and its positivity uses the same RH input in the forward direction.

## Inheritance and the finite/delocalized distinction

- The [digit-power basin atlas](all_base_digit_powers_modular_mixing_and_basins_20261208.md) proves exact accessibility and separates finite residue observations from full integer state. Decimal squaring has nine positive **periodic integers**, not nine attractors: \(1\), and \(4\to16\to37\to58\to89\to145\to42\to20\to4\). Zero is a separate fixed point if included. The [decimal cube atlas](decimal_cube_divisor_alphabet_collatz_independence_20261204/README.md) concerns a different map (in particular periods two and three should not be imported into decimal squaring).
- The [divisor balance family](collatz_mod6_20260917_divisor_balance_family.md) uses \(F\) for the count of proper divisors other than 1, \(S\) for the squarefree ones, and \(U\) for the distinct proper prime divisors. We inherit its classification \(F=U+S\) exactly for \(p,p^3,p^2qr\) with the roles distinct in the last type. We use the full role-marked count, not the value of \(\Omega\) or three unnamed terminal classes.
- The [groups-of-five comparison](groups_of_five_primegame_merged_metagraph_20261031.md) already gives hostile examples to identifying three abstract symmetry nodes with the three divisor shapes. In particular the inherited digit one-step modular law is not a law for successive attractor labels.

An exact combined hostile pair is \(220=2^2\cdot5\cdot11\) and \(820=2^2\cdot5\cdot41\). They share the \(F,U,S=(10,3,7)\) profile and are congruent mod 600, but \(220\to8\to64\to52\to29\to85\to89\), while \(820\to68\to100\to1\). The arithmetic role-marked balance and these digit basin labels do not factor through each other. For the finite cycle check: all decimal numbers with at least four digits decrease under the digit-square map, because \(81k<10^{k-1}\) for \(k\ge4\); at three digits the image is at most 243. One can enumerate starts \(1,\ldots,243\), storing the first-visit index and closing on the repeated state. The only normalized lists are the two above, and the largest entry time on that finite set is 10. This is a finite contraction and exhaustion, not a model of an analytic height tending to infinity.

## 1. Subtract the correct collisions before reading the balanced-shape mass

All convolutions below are additive in \(t=\log X\), hence multiplicative in the original integers. Let \(\mathcal P_k=\sum_p\delta_{k\log p}\) and \(\mathcal P=\mathcal P_1\), and let \(\mathcal L\) be the prime reference measure with density \(e^t/t\) on \(t\ge\log2\). Write \(P(s),L(s)\) for the Laplace transforms of \(\mathcal P,\mathcal L\), and \(E(s)=P(s)-L(s)\). Let \(\mathcal Z=\sum_{p;\ q<r,\ {\rm all\ distinct}}\delta_{\log(p^2qr)}\), where \(p\) is not ordered relative to \(q,r\) and the repeated prime remembers its role. Its Laplace transform is
\[
 Z(s)=\tfrac12 P(2s)\{P(s)^2-P(2s)\}-P(3s)P(s)+P(4s).
\]
For each repeated \(p\), expand the second elementary symmetric polynomial in all primes other than \(p\). The two collision corrections are required: dropping either one includes repeated roles that are not in \(F=U+S\).

The full balanced measure is \(\mathcal B=\mathcal P+\mathcal P_3+\mathcal Z\). Use the explicit centered comparator
\[
 \mathcal M=\mathcal B-\mathcal P_3-\mathcal L
  -\mathcal P_2*\mathcal P*\mathcal L
  +\tfrac12\mathcal P_2*\mathcal L*\mathcal L+\mathcal P_3*\mathcal L .
\]
The cube term cancels because it is already an exact separate shape, and the two reference terms with \(\mathcal P_2\) subtract the constant and linear response in the two simple-prime slots. The surviving analytic expression is
\[
 \widehat{\mathcal M}(s)
 =\tfrac12 P(2s)E(s)^2+(1-P(3s))E(s)+P(4s)-\tfrac12 P(2s)^2.
 \tag{1}
\]
This is an equality of measures by convolution, not just a leading-density comparison.

Let \(K(t)=(1-e^{-t})1_{t\ge0}\) and \(T=(K*K)*\mathcal M\). \(K*K\) gives a twice-integrated ramp with transform \(1/[s^2(s+1)^2]\). The equivalent sign criterion is
\[
 {\rm RH}\quad\Longleftrightarrow\quad T(t)\ge0\text{ for all sufficiently large real }t .
 \tag{2}
\]

## 2. Why the forward sign has a margin, and why the sign cannot hide a zero

Let \(f=K*(\mathcal P-\mathcal L)\), so \(f(t)=e^{-t}B(e^t)\) for \(B(X)=\int_2^X(\pi(u)-\operatorname{Li}_2(u))\,du\). Put \(g(t)=e^{-t/2}f(t)\). On RH, the [integrated prime-counting estimate](rh_mobius_quartic_prime_area_20261208.md) gives \(g(t)=O((1+t)^{-1})\) on its nonnegative support and
\[
 g(t)\le-\frac{2/3-C-o(1)}t,\qquad C=2+\gamma_{\!E}-\log(4\pi)<0.047 .
\]
In particular for any \(c<2/3-C\), the tail has \(g(t)\le-c/t\). In \(g*g\) the portion with both arguments \(\ge t_0\) is positive, and is at least
\[
 c^2\int_{t_0}^{t-t_0}\frac{du}{u(t-u)}
  =(2c^2+o(1))\frac{\log t}t.
\]
The two fixed-length edge portions are \(O(1/t)\) in absolute value, and \(|g*g(t)|\ll \log(2+t)/(1+t)\) everywhere. This uses the eventual sign of the actual prime discrepancy on both factors, not positivity of a generic self-convolution.

Tilt the atom measures by \(e^{-t/2}\), writing \(\sigma_j=\sum_p p^{-j/2}\delta_{j\log p}\) and \(k(t)=e^{-t/2}K(t)\). From (1),
\[
 e^{-t/2}T
 =\tfrac12\sigma_2*(g*g)+(\delta_0-\sigma_3)*(k*g)
       +(\sigma_4-\tfrac12\sigma_2*\sigma_2)*(k*k).
\]
A unit interval at height \(v\ge0\) carries \(\sigma_2\)-mass \(O((1+v)^{-1})\) by Chebyshev, and \(\sigma_2([0,t/2])\sim\log t\) by the prime reciprocal sum. Thus \(v\le t/2\) contributes at least \((c^2-o(1))\log^2 t/t\) to the first term. Its only possibly negative remaining contribution, where \(t-v\) is bounded, costs \(O(1/t)\). The two correction terms are \(O(\log(2+t)/(1+t))\): \(k\) has an exponential tail, \(\sigma_3,\sigma_4\) have finite exponential moments of positive order, and the unit-interval bound for \(\sigma_2*\sigma_2\) is \(O(\log(2+t)/(1+t))\) by summing reciprocal pairs. Therefore
\[
 \liminf_{t\to\infty}\frac{t e^{-t/2}T(t)}{\log^2 t}
 \ge (2/3-C)^2>0.38 .
\]
This is a different normalization from the \(0.003\sqrt X\) three-knot area margin. In \(X\)-units the resulting leading lower scale is \(\sqrt X(\log\log X)^2/\log X\), not a constant times \(\sqrt X\).

For the converse, \(E(s)\) has a holomorphic real-axis continuation through \(s=1\) and locally on all real \(s>1/2\), by the [prime-zeta/Möbius continuation](rh_mobius_quartic_prime_area_20261208/README.md). At an off-line zero \(\rho\) of multiplicity \(m\) with \(\Re\rho>1/2\), its local form is \(m\log(s-\rho)+\) a holomorphic term. One loop sends \(E\) to \(E+d\), \(d=2\pi i m\). Taking **two monodromy differences** of (1) leaves exactly \(d^2P(2s)\). This is not the zero germ, even if \(P(2\rho)=0\), because \(P(2s)\) is holomorphic in this half-plane and positive on its real part. Thus neither the linear subtraction nor a local zero of that coefficient can erase this branch obstruction. The ramp multiplier never vanishes there. The positive-tail Landau argument applied to \(T(t)\) now proves (2), since no corresponding real singularity exists. In fact for every \(1/2<\sigma<\sup\Re\rho\) the normalized read \(e^{-\sigma t}T(t)\) has unbounded values of both signs if RH fails: adding or subtracting \(C_0e^{\sigma t}\) creates no real singularity to the right of \(\sigma\).

**Hostile control.** A self-convolution of a signed kernel is not its autocorrelation. Two disjoint positive bumps with opposite signs give a negative mixed convolution near the sum of their centers if the supports are small enough. Replacing the product in (1) by a squared modulus would get positivity of a different read, lose holomorphic monodromy, and not give an independent proof of (2). The second difference is the algebraic sidecar that a simple sign-square slogan would discard.

## 3. One prime family and the meaning of the \(2\times2\) transport

One can test this **new** \(T(\log X)\) on \(X=p/c_0\) for any fixed \(c_0>0\), in particular on any one of the three outgoing families \(c_0=5/4,25/4,25\). Here it is sampling stability, not a claim that these are its only knots. If RH fails, put \(\beta_*=\sup\Re\rho>1/2\). For each \(\sigma>\beta_*\), the usual truncated explicit formula and partial summation give \(\pi(X)-\operatorname{Li}_2(X)=O_\sigma(X^\sigma)\); when \(\beta_*=1\) the bound for \(\sigma>1\) is trivial. Thus \(f'= \pi(e^t)-\operatorname{Li}_2(e^t)-f(t)\) a.e. and \(|f|+|f'|\ll_\sigma e^{\sigma t}\). The convolution identity before tilting gives \(|T'|\ll_\sigma(1+t)e^{\sigma t}\) a.e.: at exponent \(\sigma\), the \(j=2,3,4\) prime atom measures have finite mass after tilt, and \(K,K'\) are bounded with support on the nonnegative axis. Consequently a negative spike of size \(X^{\sigma'}\), \(\sigma'<\beta_*\) close enough to \(\beta_*\), survives on \([X,X+X^\nu]\) when \(\sigma+\nu-1<\sigma'\). Choose \(17/30<\nu<1\) and \(\sigma\) close enough above \(\beta_*\). The [short-interval PNT](https://annals.math.princeton.edu/2026/203-2/p06) supplies a prime of the chosen family there. This contradicts any eventual sign on that family.

One may also apply the same positive \(2\times2\) shifts \(c=1,4,5,20\) to this new observable, with weights \(c^{-1/2}/4\) and argument \(t+\log c\). It inherits the positive RH margin and multiplies the bad branch by \(K_2(4^{s-1/2})K_2(5^{s-1/2})\), which has no zero off the critical line. Truncation of the Laplace integral removes only compact initial intervals, hence entire terms. The derivative estimate likewise survives finite shifts. But the **three outgoing knot reduction** itself belongs to the original affine prime-area ramps and uses their actual scale overlap; a digitally coded orbit or a new convolution does not automatically reproduce that slope geometry.

**Open independent gate.** Prove eventual positivity of the explicit centered shape comparison \(T\), or of the original three outgoing prime-family reads, without assuming the verified theorem. The shape counts and decimal basins do not force it. What is now exact is the comparison kernel, its conditional numerical-scale margin, the second-monodromy obstruction, and the sparse single-family sampling implication.
