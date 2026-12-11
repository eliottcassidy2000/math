# The terminal phase becomes uniform before the physical tape does

Companion to the [fixed-tilt bridge](https://github.com/eliottcassidy2000/math/blob/cf55ac4ea53e692ce1e553f1bc202e2006ca5e47/05-knowledge/results/hadamard_rule30_renewal_exact_bridge_cutoff_20261211.md). Start with iid uniform positive lags on \(\{1,\ldots,P\}\), \(P\ge2\); condition on \(S_n\le H\), record the slack \(D=H-S_n\), and observe \(k<n\) distinct lags \(A\). The selection can be adaptive based on previous lag reads and independent randomness, but not on slack. Let \(r=n-k\), \(a_H=\Pr(S_n\le H)>0\). Then
\[
d_{\rm TV}\!\left(\mathcal L(A,D\bmod P\mid S_n\le H),
\mathcal L(A\mid S_n\le H)\otimes U_P\right)
\le \min\{1,\,P\max_b\Pr(S_r=b)/a_H\}.
\]
For any sum \(s\) of the observed lags, the unnormalized pmf of the residual slack is \(q_s(d)=1_{d\ge0} f_r(H-s-d)\), where \(f_r\) is the mass of \(S_r\). Its variation on the integer line is at most \(2\sup f_r\): convolution preserves the symmetry and unimodality of the uniform mass, and truncation to a half-line preserves unimodality. In each block of \(P\) consecutive integers, compare each entry with the block average. The block's total discrepancy is at most \(P\) times its within-block variation. Sum over blocks, use the triangle inequality on each residue, divide by two, then integrate over \(A\) and normalize by \(a_H\). Adaptation preserves independence of the unobserved lags before horizon conditioning.

In fact, record the *whole block quotient* \(\lfloor D/P\rfloor\) in addition to the transcript. The identical block argument bounds the TV error for replacing only \(D\bmod P\) by an independent uniform. This reconciles nearly perfect phase mixing with nontrivial conditioning on the absolute unused horizon.

Uniformly in \(P\), Fourier inversion or the uniform-clock local limit estimate gives \(\sup f_r=O(1/(P\sqrt r))\). At a CLT-scale cutoff \(H=\lfloor n\mu_0+b\sigma_0\sqrt n\rfloor\) where \(\mu_0=(P+1)/2,\ \sigma_0^2=(P^2-1)/12\) and \(b\) remains bounded, \(a_H\) is bounded away from zero. Therefore the terminal phase is uniform and independent of the transcript and the block quotient to \(O_b(1/\sqrt{n-k})\), even when a positive fraction of the tape is observed.

More precisely, if \(k/n\to\alpha\in(0,1)\), \(b\to b_0\), the joint limiting law of \(((s-k\mu_0)/(\sigma_0\sqrt k),D/(\sigma_0\sqrt n))\) is
\[
  (X,\;b_0-\sqrt\alpha X-\sqrt{1-\alpha}Y)\ \big|\ \sqrt\alpha X+\sqrt{1-\alpha}Y\le b_0,
\]
where \(X,Y\) are independent standard normals. This follows from the two-block CLT and conditioning on a continuity set. It remains valid jointly with an independent uniform phase on the varying finite clock, in the sense of the total-variation replacement above, using \(P\lfloor D/P\rfloor\) at an \(O(1/\sqrt n)\) error in scaled slack. With the matched tilt \(z=\exp(-\theta_n/P)\), if \(P\to\infty\) and \(\theta_n\sqrt n\to\tau\), the Taylor expansion of the tilted mean at zero gives \(b_0=-\tau/\sqrt{12}\). Consequently the wrapped geometric phase bias at fixed positive tilt is not a CLT-scale effect, even though the absolute slack is visibly truncated rather than geometric.

This is separate from, and complementary to, the [high-contact reserve argument at coupon scale](https://app.slack.com/archives/C0CR5PHT4LR/p1796990439651289) and the [sharp omitted-digit threshold](https://github.com/eliottcassidy2000/math/blob/45782922f6d3b576161ea545408e1626f6f14974/05-knowledge/results/riemann_rule30_compressed_renewal_low_phase_digit_threshold_20261211.md).
