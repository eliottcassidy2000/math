# One physical-gap scale per cutoff suffices, even one-sidedly for zeta

The [uniform cutoff bound](prime_wheel_primorial_uniform_rate_quartic_zero_abscissa_20261210.md) and [fixed Mellin projection](anchored_wheel_single_projection_sharp_cutoff_exponent_20261210.md) can be reduced to **one evaluation at each cutoff**, not an integral across the attenuation axis. For any fixed \(\tau>0\), use \(t=\tau/P\) in the [anchored wheel](anchored_metric_wheel_mellin_all_dirichlet_conductors_20261210.md). Let
\[
 D_\tau(P)=F_\infty(\tau/P)-F_P(\tau/P)
 - \mathbf1_{\zeta\ {\rm channel}}\int_P^\infty
        F_\infty(\tau y/P)\frac{dy}{y\log y}
 \qquad (P\ge2).
\]
Here the normalization of both wheels is the one in the anchor note, and the integral is only present in the real zeta channel. The sharp cutoff power of \(|D_\tau(P)|\) is \(1-\beta\), with \(\beta\) the supremum of real parts of nontrivial zeros of the target. **In the zeta channel either fixed one-sided envelope \(O_\epsilon(P^{-1/2+\epsilon})\) for \(D_\tau(P)\) is equivalent to RH.** This uses no assumption that the attenuation kernel avoids zeros.

## One missing prime resolves the entire boundary layer

Use the normalized squarefree dilation expansion of the two wheels. A retained term in their difference has at least one prime \(p>P\). If it has at least two, its dilation is at least \(P^2\), so its contribution at \(\tau/P\) is \(O_\tau(P^A e^{-c_\tau P})\). This follows by summing the exponentially decaying base kernel over all integer dilations \(\ge P^2\), since each dilation coefficient has modulus at most one. The terms with exactly one missing prime give
\[
 F_\infty(\tau/P)-F_P(\tau/P)=
 \sum_{p>P}\frac{\theta(p)}{p-2}F_P(\tau p/P)
 +O_\tau(P^A e^{-c_\tau P}).
\]
For \(P\) sufficiently large all primes in the outer sum are allowed. The wheel coefficients agree on integer gaps up to \(P\) and are bounded absolutely by \(n\) at gap \(n\); hence \(F_P(\tau p/P)\) can be replaced by \(F_\infty(\tau p/P)\) with the same exponential error after summing in \(p\). Replacing \(p-2\) by \(p\) costs \(O_\tau(P^{-1})\). Thus \(D_\tau(P)\) differs by \(O_\tau(P^{-1})\) from
\[
 S_\tau(P)=\int_{(P,\infty)}
 F_\infty(\tau y/P)\frac{d\nu(y)}{y},\qquad
 d\nu(y)=\sum_p\theta(p)\delta_p(dy)
  -\mathbf1_{\zeta\ {\rm channel}}\frac{\mathbf1_{y\ge2}}{\log y}\,dy .
\]
For real \(P\), either convention at the continuum endpoint is the same; the prime sum omits the point \(p=P\). The familiar individual-character explicit-formula bound for \(\sum_{p\le x}\theta(p)\log p-\mathbf1_{\zeta\ {\rm channel}}x\), as used in the [quartic cutoff proof](prime_wheel_primorial_uniform_rate_quartic_zero_abscissa_20261210.md), gives \(|S_\tau(P)|\ll_\tau P^{\beta-1}\log^2(2P)\) by partial summation, since \(F_\infty\) and its first derivative decay exponentially on \(u\ge\tau\). This proves the forward side, and the trivial absolute bound suffices if \(\beta=1\).

## Mellin in the cutoff, not in the attenuation

Extend \(S_\tau(x)\) by the same definition to \(x>0\); as \(x\downarrow0\) it is exponentially small. For \(\Re s<0\) an absolutely convergent exchange of integrals gives
\[
 \int_0^\infty x^{s-1}S_\tau(x)\,dx
 = K_\tau(s)\,\mathcal P(1-s),\qquad
 K_\tau(s)=\int_1^\infty F_\infty(\tau u)u^{-s-1}\,du ,
\]
where
\[
 \mathcal P(z)=\sum_p\theta(p)p^{-z}-
       \mathbf1_{\zeta\ {\rm channel}}\int_2^\infty\frac{y^{-z}}{\log y}\,dy.
\]
The kernel is entire and not identically zero (Mellin uniqueness and \(F_\infty(u)=e^{-u}+O(e^{-2u})\) at infinity). A power bound \(S_\tau(x)=O(x^{-a})\) continues the left side holomorphically into \(\Re s<a\). Dividing by \(K_\tau\) would continue \(\mathcal P(1-s)\) there **meromorphically**, whether or not \(K_\tau\) has zeros. But an off-line zero \(\rho\) would give a logarithmic singularity at \(1-\rho\): the derivative of the prime logarithm has nonzero simple-pole residue, whereas the derivative of a meromorphic function has residue zero. The continuum subtraction only removes the principal pole at \(z=1\), since the derivative of its integral is \(-2^{1-z}/(z-1)\). Higher prime powers are regular for \(\Re z>1/2\). Thus \(a>1-\beta\) is impossible when \(\beta>1/2\).

If \(\beta=1/2\), choose a nonreal critical-line zero (there are infinitely many nontrivial zeros in this case by zero counting). The prime-square term is locally \(\frac12\log L(2z,\theta^2)\) minus absolutely convergent higher powers, and is regular at that zero because \(2z\) is a nonreal point of the line \(\Re(2z)=1\), where the \(L\)-function is nonzero. The same logarithm obstruction works there. This excludes any exponent beyond the half-power line. The reduction error \(O(P^{-1})\) never interferes, since testing a too-fast exponent can always be done with \(a<1\).

## One side suffices for the zeta channel

Assume one side of the real \(D_\tau(P)\) admits the asserted envelope, so that \(C_\epsilon x^{-1/2+\epsilon}\mp S_\tau(x)\) is eventually nonnegative (enlarge the constant for the reduction error). If RH failed, choose a nonreal zero with \(\Re\rho>1/2\) and \(\epsilon<\Re\rho-1/2\). Its logarithmic singularity at \(s=1-\rho\) survives in the Mellin transform of this nonnegative function: an added envelope is regular there, and a finite-order zero of \(K_\tau\) cannot remove a branch singularity. Truncating to sufficiently large \(x\) changes the transform of \(S_\tau\) by an entire function.

On the real segment \(s<1/2-\epsilon\) the same continued transform has no real singularity. The continuum term cancels the principal singularity at zero, and \(\zeta(1-s)\) has no real zeros for \(1-s>1/2\). The envelope first becomes singular at \(1/2-\epsilon\). This contradicts the real-abscissa property of nonnegative Laplace transforms (apply it with \(y=\log x\), reversing the sign of the transform variable, as in the [wheel oscillation proof](prime_wheel_sparse_edge_half_power_and_two_sided_oscillation_20261210.md)). RH gives the stronger two-sided estimate by the forward argument above, so either one-sided test is equivalent. This is a cutoff criterion along an explicit physical scale, not a sign claim for primes.

## Real characters and a possible real zero

For a nonprincipal real primitive character, the fixed-scale **lower** envelope also tests GRH, for every sufficiently large fixed \(\tau\). No exclusion of an exceptional real zero is needed. Choose \(\tau\) so that \(F_\infty(u)>0\) for \(u\ge\tau\), possible from its \(e^{-u}\) leading term. Then \(K_\tau(s)>0\) on the real line. If the lower envelope held, the transform of \(S_\tau(x)+C_\epsilon x^{-1/2+\epsilon}\) over large \(x\) would be the transform of a nonnegative function. As before its convergence boundary, if earlier than the envelope, must be a real singularity. A first real zero \(\rho\in(1/2,1)\), encountered by moving \(1-s\) leftward from the right, does not support such a boundary. From the convergent side the prime logarithm approaches \(-\infty\) (its residue is the positive zero multiplicity), and \(K_\tau(s)\) is positive there. The Mellin integral of a nonnegative function cannot approach \(-\infty\). If there is no real singularity before the envelope, any earlier nonreal log singularity is likewise forbidden. This gives a one-sided **point evaluation** counterpart to the real-target fixed Mellin projection, with the sign forced by the real-zero obstruction.
