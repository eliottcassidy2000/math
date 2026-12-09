# Signed-cycle Gram cuts, the centered prime dilation, and a sharper 24p/25 margin

**PROVED.** On a cycle with negative total sign, uniformly feasible edge correlations stop at \(1-2/\ell\) for binary rows and at \(\cos(\pi/\ell)\) for real Gram rows. For the actual critical prime dilation, even subtracting the exact continuous principal pole leaves the sharp-truncation norm asymptotic to \(2\sqrt Y\). Using ordinary RH as supplied, a finite certified sine window shows that the proposed \(0.0049p^{3/2}\) correction still fails infinitely often at the selected prime knots: the raw defect is \(<-0.0050p^{3/2}\) on an infinite subsequence. No new independent proof of RH or GRH is asserted.

**Inheritance.** [Two tilings in a square and signed Ramanujan spectral projectors](../ramanujan_binary_gram_critical_dilation_20261209.md), [weighted binary Gram recovery](../tournament_gram_binary_tomography_20261209/README.md), [integer Pick and Jacobi dilation](../grh_real_integer_pick_matrices_20261209/OPERATOR.md), [the .0006 obstruction and .049 sufficient correction](../rh_24_25_correction_and_prime_gap_debt_20261209/README.md), [level-58 theta and its four-step walk](../ramanujan_ogg_torsion_flags_20261203/README.md), and the [least-resistance physical source recursion](../session326_exact_source_profiles_20261114/README.md). This session uses the previous certificates as inputs. The new objects are a partial cycle-completion threshold, a *pole-subtracted* operator norm, and an eight-phase sine window.

## 1. A global Gram threshold and a strictly smaller binary threshold

A binary square in a marked frame records its two triangular orientations and independent diagonal bits; it can thus preserve all original pair-comparison bits. Taking \(BB^\top\) forgets which columns witnessed an overlap, but its entries must still be simultaneously realizable. Center a collection of binary rows as sign rows \(X_i=2B_i-1\) and read correlations in one common column distribution. Label a cycle of length \(\ell\ge3\) with prescribed edge signs \(\epsilon_i\) having product \(-1\), with a prescribed correlation \(\epsilon_i r\) on each edge. The other pair correlations are unrestricted. Vertex switching reduces the pattern to all plus signs except at the last edge. It is valid to read signs from a tournament relative to chosen edge reference directions and switch those signs, but this sign product depends on the chosen reference and is not a count of directed cycles.

* **Binary.** Each actual column has \(\prod_i(\epsilon_i X_i X_{i+1})=-1\), hence at least one disagreement. On taking the expectation, \(\ell(1-r)/2\ge1\). Conversely move the unique bad edge uniformly around the cycle and choose an independent global sign to center the rows. This constructs the extreme \(r=1-2/\ell\) using \(2\ell\) equally weighted columns. Mixture with independent rows gives all smaller \(r\ge0\), with a finite common binary board for rational \(r\).
* **Real Gram.** With unit vectors, the switched constraints give a chain from \(v_0\) to \(-v_0\) of \(\ell\) spherical edges of length \(\arccos r\). Their sum is at least \(\pi\). The bound is attained by equal angles along a semicircle. For smaller \(r\ge0\), mix the endpoint Gram with the identity. Equivalently, for angles \(\alpha_i\) the least possible quadratic angular cost under \(\sum_i\alpha_i\ge\pi\) is \(\pi^2/\ell\), attained at the uniform split.

For \(\ell=3\) the exact cutoffs are: pairwise \(1\), real Gram \(1/2\), binary \(1/3\). The normalized frustrated triangle has eigenvalues \(1+r,1+r,1-2r\); choosing \(r=3/5\) gives strictly positive two-by-two minors but a negative determinant. The Pick example's sign pattern is not that frustrated triangle. There the two normalized middle correlations are both greater than .99 while the endpoint correlation is .8. Their chord lengths already violate the triangle inequality (both short chords are less than \(\sqrt{.02}\), the long one is \(\sqrt{.4}\)). More generally its exact three-point defect is \((1-a^2)(1-b^2)-(c-ab)^2\), where \(a,b\) are the short-edge correlations. A pairwise realism test checks neither chain.

This is a cycle-scale distinction: real slack is \(1-\cos(\pi/\ell)\sim\pi^2/(2\ell^2)\), binary slack \(2/\ell\). On doubling the number of subdivisions, the real slack \(x\) becomes \(1-\sqrt{1-x/2}=x/4+O(x^2)\); binary slack is cut in half. This is an exact multiscale recursion with a fixed full angular budget, not evidence that any decimals are digits of \(\pi\). It gives a concrete version of the older least-resistance rule: the optimum chooses its budget jointly, and the cheapest-looking edge need not belong to a feasible completion.

## 2. A sharper norm after subtracting the pole

Let \(H=L^2([0,1],u^{18}du)\) and conjugate by \(f(x)=e^{-19x/2}P(e^{-x})\), \(x\ge0\). The weighted \(n^{-10}\) dilation becomes \(n^{-1/2}f(x+\log n)\) exactly. For fixed \(K\), write \(\Lambda_K\) for its von Mangoldt coefficients. Subtract the unit-density prime-ideal main term at the same sharp cutoff:
\[
 \nu_Y=\sum_{n\le Y}\frac{\Lambda_K(n)}{\sqrt n}\delta_{\log n}
       -\mathbf1_{[0,\log Y]}(t)e^{t/2}dt,\qquad
 C_Y f(x)=\int f(x+t)\,d\nu_Y(t).
\]
The continuous term really is the truncated principal pole for the Pick form: before conjugation \(\int_1^Y y^{-10}P(u/y)dy\) tends on each monomial of degree \(j\) to \(u^j/(9+j)\). The symmetric quadratic Pick contribution has an additional factor of two; the theorem below is for \(\operatorname{Re}C_Y=(C_Y+C_Y^*)/2\).

For each fixed \(K\),
\[
 \|\operatorname{Re}C_Y\|\sim 2\sqrt Y,
 \qquad \sup_{\|f\|=1}\operatorname{Re}\langle f,C_Y f\rangle\sim2\sqrt Y.
\]
Extend by zero to the line for the upper comparison with the Fourier multiplier, and test arbitrarily long modulated intervals in \(x\ge0\) for the matching lower comparison. The autocorrelation at shift \(t\) of \(L^{-1/2}\mathbf1_{[0,L]}e^{i\omega x}\) is \(e^{i\omega t}(1-t/L)_+\); for fixed \(Y\) this recovers the true symbol
\[
 m_Y(\omega)=\sum_{n\le Y}\Lambda_K(n)n^{-1/2+i\omega}
            -\frac{Y^{1/2+i\omega}-1}{1/2+i\omega}.
\]
In particular the symmetric norm is exactly the supremum of \(|\Re m_Y|\). For each finite \(Y\) there are arbitrarily high simultaneous approximate returns of all the phases \(e^{i\omega\log n}\) to 1 (integer pigeonhole on a finite phase torus suffices). The continuous term tends to zero there, yielding a lower bound by the full discrete mass, which is \((2+o(1))\sqrt Y\) by partial summation and the prime ideal theorem. For \(|\omega|\le T\) with \(T\) fixed, that same theorem and integration by parts give \(m_Y(\omega)=o_{K,T}(\sqrt Y)\) uniformly, by integrating against \(\sum_{n\le x}\Lambda_K(n)-x=o_K(x)\). For \(|\omega|>T\), the discrete part is bounded by the full mass and the continuous part by \((\sqrt Y+1)/T\). First let \(Y\to\infty\), then \(T\to\infty\). The conclusion holds equally for the supremum over the polynomial core by density and boundedness at each finite cutoff.

This is stronger than an uncentered norm obstruction and different from the finite signed Möbius norm. It rules out cutoff-uniform operator-norm control even after the right centering. It does not rule out a one-sided bound against the gamma term, a fixed spectral band, or a bound on a particular prime-generated vector. Nor does it assert uniformity in \(K\). Gram coherence explains the obstruction: all translated packets can align at once, while their continuous reference disperses at high frequency.

## 3. The optimal positive finite path window beats .0049

Use the same \(X=24p/25,\lambda=25/24,\ z=\sqrt\lambda,\ h=\log\lambda\) as the earlier [knot calibration](../rh_24_25_correction_and_prime_gap_debt_20261209/README.md). Under [the supplied checked RH result](https://math.mit.edu/~drew/shortgrh/), its normalized raw difference is \(g(\log X)+o(1)\), with
\[
 g(t)=\tfrac23(z-1)+2\Re\sum_{i\ge1}a_i e^{i\gamma_i t},
 \qquad
 a_i=\frac{z-e^{i\gamma_i h}}{(1/2+i\gamma_i)(3/2+i\gamma_i)} .
\]
For a nonnegative trigonometric window of the form \(|\sum_{j=0}^b v_j e^{ijx}|^2/\sum_j|v_j|^2\), the largest real first Fourier coefficient is the maximum Rayleigh quotient of the path adjacency on \(b+1\) sites divided by two. It is exactly \(\cos(\pi/(b+2))\), attained by \(v_j=\sin((j+1)\pi/(b+2))\), as follows directly from the sine addition law and the zero endpoints. The all-ones window gets only \(b/(b+1)\). The general nonnegative-polynomial version follows also by Fejér–Riesz factorization, not needed here. The finite-path recursion is \(D_m(x)=xD_{m-1}(x)-D_{m-2}(x)\) for the characteristic determinants. On a radial band of the \(d\)-regular tree avoiding the root, orthonormal shell weights change the off-diagonal \(1\) to \(\sqrt{d-1}\), giving the finite spectral edge \(2\sqrt{d-1}\cos(\pi/(b+2))\). Its infinite limit is the [Ramanujan universal-cover threshold](https://cs-www.cs.yale.edu/homes/spielman/PAPERS/Marcus_Spielman_SrivastavaIFI.pdf). This is a path-operator relation, distinct from both Ramanujan sums and [Ramanujan's modular series for \(\pi\)](https://ramanujan.aimersociety.com/resources/published-papers/modular-equations-pi-paper); the modular series uses a four-inventory return recursion, not these path moments. Here \(\pi\) enters the finite mode through the boundary angle, and the sine weights for the certificate are bounded exactly by radicals.

Use degrees \(b=(4,3,3,3,3,3,3,3)\) at the first eight positive ordinates. Form the product of their normalized positive windows with independent phase origins chosen to anti-align with \(a_i\). In the multidimensional Fourier box \(|k_i|\le b_i\), the only frequencies matching 0 or a signed ordinate are \(k=0,\pm e_i\). The [replay](replay.js) certifies this with the first 453 entries of [Odlyzko's table](https://www-users.cse.umn.edu/~odlyzko/zeta_tables/): all 7,411,870 other integer vectors have measured separation at least 998 billionths; the maximum enclosure error is 78 billionths and the table passes beyond the entire frequency box. Thus the product has mean one, with normalized mean against \(g\) exactly
\[
 \tfrac23(z-1)-\sum_{i=1}^8 2|a_i|\cos(\pi/(b_i+2)).
\]
The replay gives strict amplitude floors for \(10^6\cdot 2|a_i|\):
\((5687,3783,3143,2532,2314,1981,1786,1662)\).
Explicitly, \(u\) is the ordinate rounded to a millesimal, \(h_0=.04082199452\), and \(|h-h_0|<10^{-12}\) by \(h=2\operatorname{arctanh}(1/49)\). At \(y=uh_0/2<1\), use
\(y-y^3/6+y^5/120-y^7/5040\) minus .000020422 as a lower bound for \(\sin(\gamma h/2)\). The exact inequality
\(|z-e^{i\gamma h}|\ge 2\sqrt z\,|\sin(\gamma h/2)|\) and \(\sqrt z>1.01\) supply the numerator factor \(4.04\), while \((u+.001)^2+9/4\) bounds the denominator. The strict weight floors are .866 and .809 from \(\cos(\pi/6)=\sqrt3/2,\ \cos(\pi/5)=(1+\sqrt5)/4\). The mean is therefore below \(.01375-.018840551<-.00509\).

Positivity of the phase window forces a real point with \(g<-.00509\). Uniform almost periodicity returns to values below \(-.00506\) on real log intervals of fixed positive width arbitrarily far out. By PNT such intervals eventually contain prime knots (remember \(p=\lambda e^t\)), and the inherited \(o(1)\) term is eventually smaller than .00006. Hence the raw difference is \(<-0.0050p^{3/2}\) at infinitely many selected prime knots. Adding \(0.0049p^{3/2}\) cannot close the eventual sign. The already certified sufficient constant is **0.049**, not 0.0049; the smallest sufficient constant remains open. No independence conjecture is used, and no search over actual astronomically large primes is needed.

## Scope and next move

The shared mechanism is preserving one compatible state across a sequence of local operations: all columns for a binary Gram, all translation phases for a prime input, and all adjacent modes of the phase window. The numerical gain from the sine window is an actual improvement of the negative lower certificate, not a fractal interpretation of a decimal. To push the positive side, optimize a phase-window lower envelope or a restricted-band **centered** quadratic estimate; an all-band norm or an unmarked pairwise spectrum is the wrong target.
