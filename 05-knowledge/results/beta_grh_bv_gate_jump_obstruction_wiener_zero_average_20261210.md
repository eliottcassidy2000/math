# A single jump obstructs an eventual beta sign, even with continuous BV padding

The [finite-step obstruction](https://app.slack.com/archives/C0CR5PHT4LR/p1796870762515639) extends to any real compactly supported bounded-variation gate with at least one genuine jump. This includes arbitrary continuous BV padding, even with a singular-continuous derivative. Under beta GRH and linear independence of its positive zero ordinates, the normalized signed prime statistic has positive logarithmic mass on both sides of zero, also when sampled **only at integer cutoffs**.

Let \(g\) be a real right-continuous BV function supported in some bounded interval of logarithmic offsets \(u\). Define
\[
 J_g(X)=\sum_p \chi_4(p)g(\log(p/X)),\qquad
 \mu=d(e^{u/2}g(u)).
\]
The values assigned at isolated endpoint jumps do not affect the continuous logarithmic limiting argument; the right-continuous convention fixes a definite integer test. Assume that the finite signed measure \(\mu\) has a nonzero atom.

## Wiener averaging along zero ordinates

The normalized factor on a beta zero, up to an irrelevant phase/sign convention, is
\[
 A_\gamma=\int_{\mathbb R}e^{(1/2+i\gamma)u}g(u)\,du,\qquad
 i\gamma A_\gamma=-\int e^{i\gamma u}\,d\mu(u).
\]
In particular the \(A_\gamma\)'s are square summable by the BV bound and zero counting. But they are **not** absolutely summable. For any fixed \(v\ne0\), Landau's exponential sum for the zeros of a fixed primitive Dirichlet \(L\)-function gives
\[
 \sum_{T<\gamma\le2T}e^{i\gamma v}=O_v(T)
\]
on GRH. For example this follows from the fixed-\(x\) Landau formula with \(x=e^{|v|}\); the Dirichlet version follows by the same contour with logarithmic derivative of \(L\) and its coefficients \(\chi(n)\Lambda(n)\). See the [Landau-type Dirichlet estimate](https://discovery.ucl.ac.uk/id/eprint/1544001/1/lvalues_accepted.pdf). The number \(N_T\) of ordinates in that shell is asymptotic to a positive multiple of \(T\log T\). The difference-set kernel \(N_T^{-1}\sum e^{i\gamma (u-v)}\) is bounded by one everywhere, and tends to zero off the diagonal and to one on it. Dominated convergence against \(\mu\otimes\overline\mu\) gives the exact Wiener limit
\[
 \frac1{N_T}\sum_{T<\gamma\le2T}|\gamma A_\gamma|^2
     \longrightarrow \sum_{u}|\mu\{u\}|^2>0 .
\]
The diagonal detects exactly the atoms; the continuous part contributes zero even if it has no pointwise Fourier decay. Since \(|\gamma A_\gamma|\le\|\mu\|_{\mathrm{TV}}\), its mean absolute value in each large dyadic shell is bounded below. Hence \(\sum_{T<\gamma\le2T}|A_\gamma|\gg_g \log T\), proving failure of absolute summability.

## The fixed bias cannot overcome a jump

Write \(y=\log X\) and \(E(y)=y e^{-y/2}[\pi(e^y;4,1)-\pi(e^y;4,3)]\). The [Rubinstein–Sarnak expansion](https://www.math.uwaterloo.ca/~mrubinst/publications/Chebyshev.pdf) gives the constant \(-1\) and ordinates \(-1/\rho\) for \(E\) in Besicovitch mean square. Stieltjes integration by parts expresses \(y e^{-y/2}J_g(e^y)\), away from coincidences of a jump and a prime, as
\[
 -\int e^{u/2}\frac{y}{y+u}E(y+u)\,dg(u).
\]
For a bounded offset interval the factor \(y/(y+u)\) can be replaced by one in mean square, using the uniform-in-bounded-offset Cesàro \(L^2\) bound on \(E\). The same bounded integral passes the finite Fourier approximants to the limit. For \(\rho=1/2+i\gamma\), integration by parts gives \(\int e^{\rho u}\,dg(u)=-\rho \int e^{\rho u}g(u)du\), so the zero coefficients of the normalized statistic are \(-A_\gamma\). Its constant is \(-\frac12\int e^{u/2}g(u)du\).

Under LI the logarithmic limiting measure is the fixed constant plus an independent symmetric phase series with the above coefficients. The square-summable tail is small with positive probability, independently of a finite initial segment. Absolute coefficients of that finite segment can grow without bound, so its attainable interval has arbitrarily large radius; any open subinterval of it has positive probability. Thus the limiting law has full support, and no eventual sign is possible on real cutoffs.

## Integer cutoffs inherit the same law

There is no need for a pointwise Lipschitz bound on \(g\). On \(x\in[Y,2Y]\), comparing \(x\) with \(\lfloor x\rfloor\) changes the log argument at each prime by \(O(1/Y)\). The pointwise difference in that summand is bounded by \(|dg|\) of the intervening log interval. Integrating \(dx/x\), each fixed prime contributes at most \(O(\|dg\|_{\rm TV}/Y)\), by interchanging the log-variable integral with the finite variation measure. Only \(O(Y)\) primes can meet the fixed-factor support, so the integrated unnormalized difference is \(O_g(1)\). Multiplying by the normalization \(O(\log Y/\sqrt Y)\) makes the normalized differences summable over dyadic shells. Taking the normalization at \(\lfloor x\rfloor\) instead of \(x\) costs the same order by the trivial \(O(Y)\) bound on the prime sum. Therefore the integer-sampled logarithmic limiting distribution agrees with the continuous one, and both strict signs occur infinitely often at integers as well.

So every eventual positive compact gate under these hypotheses must at least eliminate its atoms of variation, not just beat a numerical zero budget. A discontinuous component cannot be hidden by adding an arbitrary continuous bounded-variation correction.
