# Dyadic choices give an optimal finite-frequency cutoff for folded tilts

For the [folded-rectangle transport](https://github.com/eliottcassidy2000/abstract-structures/commit/f535f82a2b556cbb7ffb26c7f51aa1561156ba82), let \(K_t\) act by averaging shifts \(+t,-t\) after identifying \([0,1]\) with the even functions on the circle of length two. A fixed tilt need not have a spectral gap. Changing the shape at each stage gives an exact stronger result: choose
\[
t_i=2^{-i},\qquad i=1,\ldots,r.
\]
Then \(D_r=K_{t_r}\cdots K_{t_1}\) kills precisely the nonconstant cosine modes whose frequency is not divisible by \(2^r\), and on frequency \(j=\ell 2^r\) its multiplier is \((-1)^\ell\). In particular these \(r\) steps kill the first \(2^r-1\) nonconstant frequencies, the most consecutive ones any \(r\) folded tilts can kill exactly.

## Shift addresses

The distribution of \(\sum_{i=1}^r\epsilon_i2^{-i}\) for independent signs is the uniform shifted grid
\[
-1+(2a+1)2^{-r},\qquad a=0,\ldots,2^r-1.
\]
Indeed substitute \(\epsilon_i=2b_i-1\); the \(b_i\)'s are its binary address. On the length-two circle this grid has spacing \(2/2^r\). Summing its characters gives the asserted multiplier, including the sign at nonzero multiples. Equivalently the operator is the projection onto \(2^r\)-multiple modes followed by translation by \(2^{-r}\) on the circle; on those modes that translation preserves evenness.

## Exact optimality and a smoothing consequence

For any \(r\) tilts, their combined shift law is symmetric with at most \(N=2^r\) atoms. If it killed the first \(N\) cosine modes it would kill the corresponding complex Fourier coefficients too, by symmetry. But \(1,z,\ldots,z^N\) with \(z=e^{i\pi x}\) would then be orthonormal in its \(L^2\), impossible on at most \(N\) support points. Thus the dyadic schedule attains the optimal exact cutoff, regardless of any assumption on the other tilts.

On mean-zero data the exact \(H^s\)-to-\(L^2\) operator norm, with squared Sobolev weights \((1+j^2)^s\), is \((1+4^r)^{-s/2}\) for \(s\ge0\). The lower witness is the first surviving cosine. So the changing sequence has exponential smoothing, despite retaining unsmoothed operator norm one at every finite depth. The shape at each limiting step can be named by the [two mixed moments selector](https://github.com/eliottcassidy2000/math/blob/132dc569f242d84975bb477eb4b72a23565e089c/research/random_planar_registration_prescribed_tilt_by_two_moments.md). This is a composition theorem for the limiting kernels; taking a number of finite-sample gluing stages that grows with sample size requires separate error control.

## Classification of all optimal schedules

Put \(N=2^r\). A schedule of \(r\) tilts reaches that cutoff **if and only if**, in some order,
\[
 t_i=a_i/N,\qquad \{v_2(a_i):1\le i\le r\}=\{0,1,\ldots,r-1\}.
\]
The \(a_i\) may be chosen as integers between \(0\) and \(N\), so the stated valuation condition excludes zero and \(N\). All such schedules yield exactly the same midpoint shift grid and the same operator, not merely the same cutoff.

Indeed, if the first \(N-1\) nonconstant modes vanish, the \(N\) characters \(1,z,\ldots,z^{N-1}\) are orthonormal in the atomic shift law. There must be exactly \(N\) support points. The resulting square weighted Vandermonde matrix is unitary. Its row norms force equal weights; row orthogonality says that the ratio of any two distinct support points is a nonidentity \(N\)-th root of unity. This gives a translated uniform grid. All sign words must therefore be distinct (the law has \(N\) atoms and there are exactly \(N\) words), and flipping just the \(i\)-th sign shifts a point by \(2t_i\). The grid spacing forces \(t_i=a_i/N\).

Now factor the Fourier multiplier at frequency \(j\): the \(i\)-th term vanishes iff \(ja_i\equiv N/2\bmod N\), exactly when \(v_2(j)+v_2(a_i)=r-1\). Killing all \(1\le j<N\) is equivalent to covering all \(r\) possible valuations with the \(r\) tilts. Conversely those valuations kill all the required modes. The unique odd numerator makes the grid shifted by an odd multiple of \(1/N\); thus it is the midpoint grid of the dyadic schedule.