# One integer-valued quadratic resolves all dyadic scalar collisions

December 10, 2026. The [spare-bit decoder](dyadic_scalar_coupled_sharp_decoding_depth_20261210.md) distinguishes arbitrary multisets of weights in a known interval of \(Q=2^J\) consecutive integers using \((W,U)\) modulo \(2Q\), where \(U=\sum_i S_i,\ W=\sum_i w_i S_i\) and \(S_i=X_i^2+Y_i Z_i\) are independent with uniform independent inputs. At modulus \(Q\) even all integral-coefficient polynomial readings can collide. Now hold the modulus fixed: for every \(Q\ge4\), the triple
\[
 (U,W,V),\qquad V=\sum_i\binom{w_i}{2}S_i \pmod Q
\]
determines the arbitrary weight multiset. Magnitudes suffice, and the proof needs no assumption about the occupied support. This uses an integer-valued polynomial with denominator two, not a higher register for the observed sums. The input labels are genuine integers with known representatives: \(\binom w2\bmod Q\) does not in general descend to a function on \(\mathbb Z/Q\).

## Two marked roots

Let \(I\) be the known interval, padded to length \(Q\) if necessary; \(I_0,I_1\) its even and odd sites. For any \(x\in I_0,y\in I_1\), the probe
\[
 P_{xy}(w)=(w-x)(w-y)/2=\binom w2+(1-x-y)w/2+xy/2
\]
is a linear combination of the three marks with integer coefficients. For \(w\in I_b\) let \(r=x\) if \(b=0\), \(r=y\) otherwise. If \(w=r\), then the probe gives zero. Otherwise its valuation is exactly \(v_2(w-r)-1\): the other factor is odd. Since \(0<|w-r|<Q\), this valuation never exceeds \(J-2\). Thus no factor is sampled at the Fourier zero (conductor two).

For \(e_Q(t)=e^{2\pi it/Q}\), the squared Fourier magnitude of one uniform scalar at conductor \(2^k\) is \(2^{1-3k}\) for \(k\ge2\), and is 1 at conductor 1. Indeed the \(YZ\) term averages to \(2^{-k}\), and the usual quadratic-sum squared magnitude is \(2^{1-k}\): after writing the sum of differences using \(x'=x+h\), the sum over \(x\) vanishes unless \(2h=0\bmod 2^k\), and the two surviving phases are both 1. At conductor two the two square phases cancel instead. Independence gives the following exact log-magnitude array, where \(m_b\) is the multiplicity vector on \(I_b\):
\[
 L_{xy}=\log_2\left|\mathbb E e_Q\left(\sum_i P_{xy}(w_i)S_i\right)\right|^2
       =(C_0m_0)_x+(C_1m_1)_y ,
\]
with \(C_b(r,r)=0\) and \(C_b(r,w)=1-3(J+1)+3v_2(w-r)\) for \(w\ne r\). Each \(C_b\) is
\[
 A_b-(3J+2)\mathbf1\mathbf1^\top,\qquad
 A_b=5\,\mathrm{Id}+3\sum_{j=1}^{J-1}\bigl[\mathbf1_{r\equiv w\bmod2^j}\bigr]_{r,w\in I_b}.
\]
Each summand is a block Gram matrix; \(\lambda_{\min}(A_b)\ge5\).

## The two totals and the stable inverse

The conductor-four reading of \(U\) has squared log magnitude \(-5N\) for total \(N=\sum_w m_w\). Using the same marks, \(1-w^2=1-w-2\binom w2\) has odd value for even \(w\), zero mod 4 for odd \(w\). Its conductor-four reading therefore has squared log magnitude \(-5N_0\) for the even-site total \(N_0\). Hence \(N_1=N-N_0\). No zero Fourier magnitudes enter either count.

Holding the other anchor fixed, the pair probes determine \(C_bm_b\) modulo constants. Let \(\Pi_b\) be orthogonal projection onto the sum-zero subspace on \(I_b\). Subtract the known constant vector of mass \(N_b\) from \(m_b\) and project the equations. The remaining system has operator \(\Pi_b A_b\Pi_b\) on that subspace, with least eigenvalue at least 5. It inverts there, with norm at most \(1/5\) in centered squared-log-magnitude units conditional on the class totals. The two probe stars with one fixed opposite-parity anchor each use only \(Q-1\) distinct pair probes, plus the two total readings. This stability is about logarithms, not the cost of estimating small raw Fourier magnitudes.

Thus, without changing the modulus, the octet and quartet ambiguities disappear at arbitrary multiplicity. Within the degree-at-most-two integer-valued polynomial family, denominator two is sharp in the worst case for \(J\ge4\), by the integral-coefficient lower bound. The informational distinction is a half-integral coefficient on the local product, rather than a universal requirement for a longer output register. Direct finite sums checked the two-root magnitudes at \(Q=8,16,32\) for all site and root choices (128, 1024, and 8192 triples, respectively).
