# Third-order angular readouts recover digit masks up to translation

2026-12-10. Second-order base-shift correlations of full-digit products record only the multiset of pairwise mask distances. The [deterministic-weight cubic correlation](https://github.com/eliottcassidy2000/math/commit/d8b429b9d7667ba05edc0c219451c56308640e4e) already repairs that loss; here the inputs are actual angular third moments, not deterministic weight data. Even large families of different masks share all those correlations. The next order is different: **the full signed-lag table of angular third cumulants identifies a finite digit mask up to translation**, in every integer base \(b\ge2\). This is an exact statement for the finite-mask boundary law, not for its Gaussian scaling limit. It uses the boundary increment of the [digit-run forecast](https://github.com/eliottcassidy2000/math/commit/df81389a75c0221a4ce8a0fc3001a97e304431c4).

## The third-order source does not vanish

Let \(T\theta=b\theta\bmod1\) on Haar angle and use
\[
 g(\theta)=\log|1-e^{2\pi i\theta}|,\qquad
 h=g-b^{-1}g\circ T.
\]
The Fourier coefficients of \(h\) at nonzero indices \(n\) are \(-1/(2|n|)\) if \(b\nmid n\), and zero otherwise. Thus \(h(T^j\theta)\) is a reverse martingale difference in the base-\(b\) digits. Form the centered third-order table \(C_h(s,t)=E[h(\theta)h(T^s\theta)h(T^t\theta)]\), using stationary extension to define negative lags. Equivalently translate the three indices to make their minimum zero. Whenever the earliest index occurs just once the expectation is zero by conditioning on all subsequent digits. Apart from the origin, the only possible nonzero entries are translates of
\[
 c_k=E[h(\theta)^2h(T^k\theta)],\qquad k\ge1 .
\]
They are **strictly negative**. Indeed every nonzero Fourier term of \(h\) is negative, so \(\widehat{h^2}(m)\) is nonnegative and is positive at every nonzero multiple of \(b\) (use frequencies 1 and \(m-1\)). It is \(O(\log(2+|m|)/(1+|m|))\), by convolving the harmonic coefficients and splitting the sum into the neighborhoods of 0 and \(m\) and their complement. Pairing against \(h\circ T^k\) therefore gives a strictly negative sum, of absolute size \(O_b((k+1)b^{-k})\). All pairings are justified in \(L^2\) since \(h\) has finite fourth moment; the convolution is absolutely convergent at each index by Cauchy–Schwarz. The third-order table is thus absolutely summable. Its two-dimensional Fourier series, called the bispectrum, is continuous and nonzero on some open rectangle.

## The third-order filter preserves the missing phase

For a nonempty finite mask \(I\), let \(X(z)=\sum_{i\in I}z^i\), and let the signed-endpoint and martingale-weight series be
\[
 E(z)=(z-1)X(z),\qquad W(z)=E(z)/(1-z/b)=\sum_k w_k z^k.
\]
The boundary log for a shifted view is \(S_a=\sum_k w_k h(T^{k+a}\theta)\). This is the same random variable in \(L^3\) as the telescoped product of the digit factors in view \(z\mapsto z^{b^a}\), for \(a\ge0\). The tail of \(w\) is geometric. By stationarity, all the signed-lag third cumulants are obtainable from nonnegative shifts; the variables have mean zero so these are the third joint moments. One may also read them as limits of finite-mask radial moments, by \(L^3\) convergence of each boundary log factor. No uniformity in the mask size is needed.

For circle variables \(z,u\), the Fourier series of \(E[S_0 S_s S_t]\) is
\[
 B_h(z,u)\,W(zu)W(z^{-1})W(u^{-1}).
\]
This follows by shifting the indices in each summand, with absolute summability from the source table and the \(\ell^1\) weights. Thus if two masks have the same third table, their products \(X(zu)X(z^{-1})X(u^{-1})\) agree on an open rectangle: divide out \(B_h\) and the known filters there, avoiding the unit factors whose zero sets have empty interior. The equality is then an identity of Laurent polynomials, by holding one circle coordinate fixed and applying the one-variable identity principle twice. If each third table was normalized by its own standard deviation cubed, the conclusion is the same up to a positive scalar.

To recover the mask, let \(r(z)=Y(z)/X(z)\) for the two polynomials, normalized to have \(r(1)=1\). Their triple-product identity says \(r(z)r(u)r((zu)^{-1})=1\) locally around \(1,1\). Taking \(u=1\), then substituting back, gives \(r(zu)=r(z)r(u)\). Differentiate in \(u\) at 1 to get \(zr'(z)=r'(1)r(z)\) as a rational identity. A rational function satisfying this has no zero or pole except at 0 or infinity, so it is \(z^t\) for an integer \(t\). Undoing the normalization could only multiply \(Y\) by a scalar relative to \(z^tX\); the nonzero coefficients of both masks are 1, so that scalar is 1. Conversely translation leaves the entire third table unchanged by stationarity. Thus the signed third-order observer recovers orientation too, unless reflection is already a translation of the mask.

For a small example, take the two masks \(\{0,1,3\}+\{0,5,15\}\) and \(\{0,1,3\}+\{0,10,15\}\). Their second factors are reflections, hence the masks are homometric. The triples \(\{i,i+2,i+12\}\) occur twice in the first mask and once in the second. Their bispectra differ even though every base-shift covariance agrees. In a growing-mask Gaussian limit these order-three distinctions need not survive normalization; the recovery result is about the exact moments.
