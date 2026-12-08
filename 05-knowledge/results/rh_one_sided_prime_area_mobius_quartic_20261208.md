# A one-sided prime-area criterion, with its additive and spectral coordinates

Let \(A(X)=\sum_{p\le X}(X-p)\log p\) and \(D_a(X)=A(aX)-a^2A(X)\), \(a>1\). This note develops the user's doubling premise; it does not establish its sign unconditionally.

## A. Positive slack under RH; converse tolerates square-root-scale error

Let \(B(X)=\sum_{n\le X}(X-n)\Lambda(n)\). The integrated [explicit formula](https://dlmf.nist.gov/25.16) is
\[
B(X)=\frac{X^2}{2}-\sum_\rho\frac{X^{1+\rho}}{\rho(\rho+1)}+O(X).
\]
The zero sum is absolutely convergent. Ordinary PNT on the square layer gives \(\sum_{p^2\le X}(X-p^2)\log p=\int_0^X\theta(\sqrt u)\,du=(2/3)X^{3/2}+o(X^{3/2})\). Higher powers contribute \(O(X^{4/3}\log^2 X)\), even by counting all possible prime bases trivially. Thus
\[
A(X)=X^2/2-\tfrac23X^{3/2}
       -\sum_\rho\frac{X^{1+\rho}}{\rho(\rho+1)}+o(X^{3/2}).
\]
On RH, \(|\rho+1|\ge |1-\rho|\). The Hadamard product of the completed zeta function \(\xi(s)\), evaluated at 0 and 1 using the reflection \(\xi(s)=\xi(1-s)\), gives
\[
\sum_\rho\frac{1}{|\rho|^2}
=\sum_\rho\frac{1}{\rho(1-\rho)}
=-2\xi'(0)/\xi(0)=2+\gamma_E-\log(4\pi)=C=0.0461914\ldots.
\]
In particular
\[
\frac{D_a(X)}{a^2X^{3/2}}
\ \ge\ \tfrac23(1-a^{-1/2})-(1+a^{-1/2})C-o(1).
\]
The error here is uniform in \(a\ge1\): take the tail supremum of the normalized error for all heights at least \(X\). At \(a=2\), \(D_2(X)\ge(0.4656338\ldots-o(1))X^{3/2}\). Simultaneously for every \(a\ge4/3\), the displayed right side is eventually strictly positive, since the threshold from this bound is \(((2/3+C)/(2/3-C))^2=1.3199492\ldots\). No claim about arbitrarily short dilations follows. Also \(A(X)\le X^2/2-(2/3-C-o(1))X^{3/2}\).

**Converse.** For any fixed \(a>1\), RH follows already from \(D_a(X)\ge-K X^{3/2}\) eventually for any fixed \(K\ge0\). Indeed, the Mellin transform with weight \(X^{-s-2}\) is, up to an entire term from the bounded starting interval,
\[
\frac{a^{s+1}-a^2}{s(s+1)}\left[-\frac{\zeta'}{\zeta}(s)
                       -\sum_{p,\,k\ge2}\frac{\log p}{p^{ks}}\right].
\]
The second term is analytic for \(\Re s>1/2\). The multiplier cancels \(s=1\) but does not vanish at any zero with \(1/2<\Re s<1\). Nor is there a real singularity for real \(s>1/2\): \(\zeta\) has no real zero there (on \((0,1)\) use the alternating eta series). Adding the eventual nonnegative buffer \(K X^{3/2}\) only adds a possible pole at \(s=1/2\). By Landau's positivity argument the abscissa of convergence of this nonnegative tail must be a real singularity if finite. For a short proof, expand its transform about a real point right of the abscissa: in the leftward Taylor variable every coefficient is an integral of a nonnegative weight times \((\log X)^k/k!\). If continuation across the real abscissa were analytic, Taylor convergence and monotone convergence would force the defining integral to converge farther left. A right-of-line zero would therefore contradict absence of a real singularity above \(1/2\).

Exactly the same argument with \(X^2/2-A(X)+KX^{3/2}\) gives a second one-sided criterion. Thus the area staying under its limiting parabola and the eventual dyadic increase are both equivalent to RH, though neither implies the other by elementary pointwise comparison of functions.

## B. The half-prime hinge and the deterministic square correction

For integer \(N\), the only possible interior kink of \(D_2\) on \([N,N+1]\) is at \(N+1/2\) if \(2N+1\) is prime. At that kink the slope increases by \(2\log(2N+1)\); at integer primes the slope decreases by \(4\log p\). On each unit interval the linear-interpolation error therefore has magnitude at most \(\frac12\log(2N+1)\). In particular eventual nonnegativity **at integers alone** implies RH by the buffered converse. Alternatively, checking all large half-prime vertices \(p/2\) suffices even for the literal real inequality: between those vertices every interior slope jump is downward, so the graph is concave on each such interval and lies above its endpoint chord. Both discrete criteria are equivalent to RH.

There is also a Möbius-only version that avoids reconstructing the entire prime-power census: put \(D_{B,a}=B(aX)-a^2B(X)\). At \(a=2\) the bound \(D_{B,2}(X)\ge-cX^{3/2}\) eventually is equivalent to RH for any fixed \(c>(4+2^{3/2})C=0.3154147\ldots\), by the same Mellin argument and the same noise bound. Equivalently one can give the original von Mangoldt ramp a deterministic subtractive baseline \((2\eta/3)X^{3/2}\); its dyadic slope is eventually positive under RH for \(\eta>0.4038349\ldots\), and that sign implies RH. The coefficient here is a sufficient bound from the triangle inequality, not claimed optimal. At \(\eta=0\), the uncentered dyadic test on \(B\) fails even under RH: \(X^{-3/2}D_{B,2}\) is a nonzero real uniformly almost-periodic zero sum plus \(o(1)\), with mean zero. Such a sum takes both signs and returns to both along arbitrarily large log heights, by almost-periodicity. This is why the prime-square layer is the effective directional bias, not a dispensable detail.

## C. Two graphs and two Möbius operations

On the additive side \(A(N)=\sum_{p+k=N,\; k\ge1} k\log p\); it is a weighted summand graph cut. Explicitly \(D_2(X)\) gives the weight \(3p-2X\) to \(p\le X\) and \(2X-p\) to \(X<p\le2X\), multiplied by \(\log p\). The negative portion ends at \(p=2X/3\), not at the dyadic split \(X\). This is a natural site for a matching proof, but equal counts on the two sides are not a weighted matching.

The multiplicand graph has \(n=dm\) and \(\log n=\sum_{d\mid n}\Lambda(d)\). Divisor Möbius inversion yields the exact nested formula
\[
 B(X)=\sum_{d\le X}d\,\mu(d)\, H(X/d),\qquad
 H(y)=\sum_{m\le y}(y-m)\log m .
\]
For \(N=\lfloor y\rfloor\), \(H(y)=\sum_{j=1}^{N-1}\log(j!)+(y-N)\log(N!)\). The additive tent comes after divisor cancellation; it is not a statement about counts of factor pairs alone. Separately, Möbius inversion on the **exponent** index gives \(\theta(x)=\sum_{k\ge1}\mu(k)\psi(x^{1/k})\) (finite sum). This second inversion, specifically its \(k=2\) term, creates the main directional bias. The two Möbius operations act on different axes.

For comparison with \(\pi-\operatorname{Li}\), set \(\operatorname{Li}_2(X)=\int_2^X du/\log u\), \(E=\pi-\operatorname{Li}_2\). Stieltjes integration by parts gives the exact conversion
\[
 A(X)-(X-2)^2/2=\int_2^X \left(\log u-\frac{X-u}{u}\right) E(u)\,du.
\]
This kernel itself changes sign. Consequently the area result does not suggest that \(\pi-\operatorname{Li}\) has to have constant sign. It is a different observation of the same arithmetic. The [Schoenfeld bound](https://www.ams.org/mcom/1976-30-134/S0025-5718-1976-0457374-X/S0025-5718-1976-0457374-X.pdf) under RH is \(|\pi(x)-\operatorname{li}(x)|\le\sqrt x\log x/(8\pi)\) for \(x\ge2657\); its \(1/8\) should not be treated as a rotational symmetry of the zeros.

## D. The actual quartic symmetry and a moment positivity formulation

In centered coordinates \(w=s-1/2\) the exact symmetries are \(w\mapsto-w\) and \(w\mapsto\bar w\). A generic quartet \(w=\pm x\pm i\gamma\) has polynomial
\[
 (w^2-(x+i\gamma)^2)(w^2-(x-i\gamma)^2)
 =w^4+2(\gamma^2-x^2)w^2+(x^2+\gamma^2)^2.
\]
In the quotient \(u=w^2\) its discriminant is \(-16x^2\gamma^2\). An off-line complex quartet gives conjugate nonreal roots there; a line pair gives one negative real root. The generic quartic formally degenerates to its square when the orbit loses its second pair; this does not assert analytic multiplicity two. Cutting to one quadrant keeps every generic orbit. An eightfold action generated by \(w\mapsto iw\) and conjugation would identify a legitimate imaginary ordinate with a real zero, which zeta does not have in the open strip. The omitted sign/angle is actual information, as in the octad and tournament examples.

On the Riemann sphere the Möbius map \(z=(s-1)/s\) exchanges functional-equation partners by \(z\mapsto1/z\). The line becomes \(|z|=1\), and \(z+z^{-1}=2+1/[s(s-1)]\) takes it to the real segment \([-2,2]\) (2 is its endpoint at infinity). This Möbius map is geometric; the arithmetic Möbius function in the divisor formulas is a different operation.

One explicit bridge from the quartic fold back to positivity: let \(F(u)=\xi(1/2+\sqrt u)\), an entire function since the centered \(\xi\) is even. Its growth order is at most \(1/2\); hence it has a genus-zero product, and its nonzero roots \(u_j\) carry the multiplicities from the \(\pm w\) pairs. Put \(r_j=-1/u_j\) and let \(m_n=[z^n]F'(-z)/F(-z)=\sum_j r_j^{n+1}\). On RH these are the moments of \(\sum_j r_j\delta_{r_j}\) on the positive real axis. Conversely, if the two Hankel forms \((m_{i+j})\) and \((m_{i+j+1})\) are positive semidefinite at all finite sizes, the [Stieltjes moment criterion](https://par.nsf.gov/servlets/purl/10492008) supplies a positive measure on \([0,\infty)\). Since \(\sum|r_j|<\infty\), the \(m_n\) are exponentially bounded, forcing the representing measure to have bounded support. Its generating transform \(\int (1-zt)^{-1}\,d\mu(t)\) then extends holomorphically off a positive real ray. It equals \(F'(-z)/F(-z)\) near zero. Any nonpositive or nonreal pole of the latter would contradict that continuation, so all \(u_j\) are negative real. This is RH. The forms keep sum-index pair weights, not just separate moment cutoffs; it is spectral positivity on the folded plane, distinct from yet equivalent to the single prime-area sign. No positivity proof for these forms is claimed.
