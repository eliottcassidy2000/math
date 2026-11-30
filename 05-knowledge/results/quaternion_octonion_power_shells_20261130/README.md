# Fourth and eighth powers in quaternionic and octonionic norm shells

2026-11-30. Continuation of [the Gaussian eighth harmonic and \(E_8\) factor](../gaussian_eighth_harmonic_e8_trace_clock_20261130/) and [the eight-sheet octonionic associator](../session167_recurring_structures_20261103/octonion/NOTE.md). We distinguish **powers in the algebra**, **harmonic polynomial probes**, and **the dimension of the surrounding lattice**. Mixing them obscures the exact transfer.

## 1. A single power does not see associativity

In \(\mathbb H\) and \(\mathbb O\), a nonreal \(x\) with \(N(x)=n>0\) can be written \(\sqrt n(\cos\theta+u\sin\theta)\) with \(u^2=-1\). All powers stay in the associative complex plane \(\mathbb R+\mathbb R u\). Thus \(x^8=(x^4)^2\), and
\[
 \Re(x^8)=2\Re(x^4)^2-n^4.
\]
This is exactly the square-of-phase operation for the Gaussian character, now in each individual imaginary direction. It is not a multiplicative character of all quaternionic or octonionic units. See [Baez, The Octonions](https://arxiv.org/abs/math/0105155) for alternativity, norm and the associator.

There is a precise limit to a one-element test. For three factors the alternative bracketings have the same norm and real part: using the composition-algebra pairing,
\(\Re((xy)z)=\langle xy,\bar z\rangle=\langle x,\bar z\bar y\rangle=\Re(x(yz))\).
They therefore have identical real parts of **all** powers, even when the elements differ. A fourth marked multiplication can read the hidden direction. In the repo's Cayley–Dickson convention let

    x=1+e1, y=e2, z=e4, w=1+e6+e7.

The two intermediate products are \(e_6+e_7\) and \(e_6-e_7\). For \(A=((xy)z)w\), \(B=(x(yz))w\), the common squared norm is 6, but their real parts are \(-2,0\). Their fourth real-power readings are \((-28,36)\), and their eighth readings are \((272,1296)\). This is an exact extension of the old signed-basis example: merely changing the sign of a pure basis unit is invisible to even powers; the fourth marked contact lets that sign interfere with a common component.

## 2. The quaternionic shell: quartic cancellation and the second 4/3

Take the Hurwitz order \(\mathcal H=\mathbb Z^4\cup(\mathbb Z+\frac12)^4\), with squared norm \(N\), so \(\sqrt2\mathcal H\) is isometric to the even \(D_4\) lattice. Set \(q=e^{2\pi i\tau}\),
\[
 D(\tau)=\eta(\tau)^8\eta(2\tau)^8,\qquad
 K(\tau)=2E_2(2\tau)-E_2(\tau).
\]
These have weights 8 and 2 at level 2; \(D\) vanishes simply at both cusps and nowhere in the upper half-plane. See [Elkies's \(D_4\) notes](https://people.math.harvard.edu/~elkies/M272.19/nov13.pdf) and [the quaternionic design/weighted-theta paper](https://arxiv.org/abs/2507.01358).

Let \(C_d(x)=N(x)^{d/2}U_d(\Re x/\sqrt{N(x)})\), with \(U_d\) the second-kind Chebyshev polynomial. These are homogeneous harmonic zonal polynomials in dimension four (the Gegenbauer parameter is 1). The generating function or the sine formula gives, for \(d\ge2\),
\[
 2\Re(x^d)=C_d(x)-N(x)C_{d-2}(x).
\]
The positive-degree harmonic theta series of degrees 2 and 4 vanish on this lattice. They would have levels and weights \(\Gamma_0(2)\), 4 and 6, but the first cuspidal weight is 8 (divide by \(D\); a holomorphic negative-weight form is zero). In particular **the literal fourth-power sum over every Hurwitz norm shell is zero**, not just its harmonic part. The unit shell gives the geometric 24-cell version of this cancellation.

For degree 6 and 8, weighted theta gives
\[
 \Theta_{\mathcal H,C_6}=24D,\qquad \Theta_{\mathcal H,C_8}=24KD.
\]
One can check these by the valence bound (index 3, weights 8 and 10; check through \(q^2\)). Directly, the \(q,q^2\) coefficients for \(C_6\) are \(24,-192\), and for \(C_8\) they are \(24,384\). At norm 1 there are two points at scalar \(\pm1\), six at 0 and sixteen at \(\pm1/2\) in total. At norm 2 there are twelve at scalar 0 and twelve at \(\pm1\) in total, each of squared norm 2. These give the stated coefficients by the \(U_d\) recurrence.

Consequently
\[
 \boxed{\sum_{x\in\mathcal H}\Re(x^8)q^{N(x)}
     =16D(\tau)\big(E_2(2\tau)-E_2(\tau)\big).}
\]
Indeed it is \(12(KD-(q\,d/dq)D)\), and the logarithmic derivative of \(D\) is \((E_2(\tau)+2E_2(2\tau))/3\). The difference \(K-(q\,d/dq)\log D\) is precisely \((4/3)(E_2(2\tau)-E_2(\tau))\). This is a second appearance of **4/3**, this time from the logarithmic derivative of the level-two cusp form, not from the coefficients of the Gaussian \(E_4\) correction. The first nonzero unmarked eighth-power coefficient is \(384\) at \(q^2\); zero coefficients at \(q,q^4\) show that this is not uniform shellwise positivity. The series itself is positive at \(\tau=it\), since \(D(it)>0\) and the nonconstant coefficients of \(E_2(2\tau)-E_2(\tau)\) are positive.

Marking a Gaussian plane instead does keep the fourth harmonic. On the Lipschitz sublattice \(\mathbb Z^4=\mathbb Z[i]\oplus\mathbb Z[i]j\), use the probe \(P_d(x)=\Re(x_0+ix_1)^d\) on the *projection* to the first plane. Its theta separates as \(4 f_d(\tau)\sum_{c,e\in\mathbb Z}q^{c^2+e^2}\). This holds for both 4 and 8. The full Hurwitz average cancels the degree-4 projected probe as well; the marked Gaussian plane and the rotationally averaged quaternion are different measurements.

## 3. Octonions: ordinary eighth-power sums recover Ramanujan tau

Let \(\mathcal O\) be a unital octavian order, with squared norm \(N\) integral and \(\sqrt2\mathcal O\) isometric as a lattice to \(E_8\); its 240 norm-one elements form a Moufang loop, not a group. See [Baez's integral octonions](https://math.ucr.edu/home/baez/octonions/integers/integers_10.html). Write \(r_8(n)=|\{x\in\mathcal O:N(x)=n\}|=240\sigma_3(n)\) for \(n>0\), and \(\Delta(\tau)=\sum_n\tau(n)q^n\).

**Theorem.** For every positive integer \(n\),
\[
 \boxed{\displaystyle
 \sum_{N(x)=n}\Re(x^4)=\frac3{10}n^2r_8(n),\qquad
 \sum_{N(x)=n}\Re(x^8)=72\,\tau(n).}
\]

**Proof.** The \(E_8\) shells are spherical 7-designs; equivalently all their harmonic sums in positive degree at most seven vanish. It follows from the weighted-theta cusp weights \(4+d\) for even \(d=2,4,6\), and antipodality for odd degrees; [de la Harpe–Pache–Venkov](https://arxiv.org/abs/math/0505510) gives the general setting. For a uniform point on the unit 7-sphere the angle from the real axis has density proportional to \(\sin^6\theta\) on \([0,\pi]\). Its expansion is \((10-15\cos2\theta+6\cos4\theta-\cos6\theta)/32\), so the spherical means of \(\Re(x^4)=\cos4\theta\) and \(\Re(x^8)=\cos8\theta\) are \(3/10,0\). This proves the first identity by design. By the harmonic decomposition of a homogeneous polynomial of degree 8, the eighth-power polynomial has just one part remaining after shell summation: its homogeneous degree-8 harmonic. Its radial degree-zero part is zero by the spherical mean, and degrees 2,4,6 average to zero on every shell. Weight 12 level one forces its theta to be a scalar multiple of \(\Delta\).

Read that scalar on the 240 roots with one root corresponding to 1. The scalar parts are \(-1,-1/2,0,1/2,1\) with multiplicities \(1,56,126,56,1\); count in ordinary even/half-integral \(E_8\) coordinates along the root \(e_1-e_2\) (scalar part \((x_1-x_2)/2\) in unscaled \(E_8\) coordinates). The two absolute-half families give \(\cos8\theta=-1/2\), the other 128 give 1. This yields \(128-56=72\). QED.

The earlier Gaussian note’s planar \(E_8\) probe had first coefficient 120 and its theta was \(120\Delta\). Hence **the exact whole-shell conversion factor is \(5/3\)** from the intrinsic octonionic eighth-power sum to that specific planar probe in the former norm-two coordinates. Their individual site readings do not agree. This is a conversion through the unique weight-12 cusp form. It is not a new equality of the corresponding Gaussian and octavian \(L\)-functions.

**A fourth-power variance statement.** Pick a point uniformly from the shell and write \(Y_n=\Re(x^4)/n^2\). The first identity gives \(\mathbb EY_n=3/10\); the single-element identity in §1 gives
\[
 \operatorname{Var}(Y_n)=\frac{41}{100}
   +\frac{36\,\tau(n)}{n^4r_8(n)}.
\]
Here \(41/100\) is the continuous unit-7-sphere variance. Thus Lehmer's nonvanishing question for \(\tau(n)\) is exactly whether the variance of the normalized octavian fourth-power readings can ever equal that sphere baseline. This is a reformulation, not a proof of nonvanishing. For example norm 1 contributes eighth-power sum \(72\), but norm 2 contributes \(-1728\). A proposed positivity proof based only on norm-one units therefore fails at the next shell.

Finally, neither the 24 Hurwitz units nor the 240 octavian units has order eight: \(2\Re x\) is integral at norm one, so the possible single-element orders are \(1,2,3,4,6\), and the fourth and eighth real readings agree on every such unit. The order-eight phase \(e^{i\pi/4}\) exists in each complex slice, but need not be integral (indeed it is not in either of these orders containing their standard real unit). This distinguishes the cyclic kernel of the Gaussian eighth-power phase, the eight-dimensional octonion algebra, and the old eight-sheet associator. It also explains why the next full norm shell, rather than another unit power, is the right place to look for a new scalar signal.

Run `node replay.js` for exact integer checks through norm 8 via the quadratic trace recurrence and a direct four-factor multiplication check. No Hecke-GRH or Lehmer bound is asserted.
