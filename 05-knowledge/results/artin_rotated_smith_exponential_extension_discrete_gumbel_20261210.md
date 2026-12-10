# Exponentially many Frobenius digits give a lattice Gumbel repair threshold

The [simultaneous Gaussian transition](artin_rotated_smith_double_limit_gumbel_rank_threshold_20261210.md) uses subexponential extension degrees. When the number of base-\(p\) Frobenius digits \(t\) is itself exponential in \(d\), the repair threshold moves a positive fraction above half rank. A large-deviation Poisson calculation gives the next correction and exposes the integer-rank lattice: at this scale one rank step is already as large as the fluctuations.

Fix a prime \(p\), let \(q=p^t\), and assume \(\log t/d\to\kappa\in(0,\infty)\). Choose an exponent mode uniformly, conditional on noninvariance in the \(q\)-linear bank. Put
\[
 K(\lambda)=\log\int_0^1e^{\lambda v}dv,\qquad
 I(a)=\sup_\lambda(\lambda a-K(\lambda)).
\]
Let \(\alpha_d\in(1/2,1)\) solve \(I(\alpha_d)=(\log t)/d\), and \(\lambda_d>0\) satisfy \(K'(\lambda_d)=\alpha_d\); write \(\sigma_d^2=K''(\lambda_d)\). Define for integer rank \(r\)
\[
 x_{d,r}=\lambda_d(r-d\alpha_d)
            +\tfrac12\log d+\log(\lambda_d\sqrt{2\pi\sigma_d^2}).
\]
Uniformly for integer \(r\) with \(x_{d,r}\) in any fixed bounded interval,
\[
 \boxed{\quad \Pr(\text{no repair needed at rank }r)
       =\exp[-e^{-x_{d,r}}]+o(1).\quad}
\]
Thus the location is \(d\alpha_d-(\log d)/(2\lambda_d)+O(1)\). The step spacing in \(x_{d,r}\) tends to the strictly positive \(\lambda_\kappa\), so replacing the lattice threshold by a floor after a continuum normalization need not give one continuous limiting CDF. In particular the leading rank fraction converges to the rate-function solution \(I(\alpha_\kappa)=\kappa\), rather than \(1/2\).

## Independent marginal and exponentially rare dependent pairs

Use the complementary formulation of the [rotated Smith formula](artin_extension_field_marks_rotated_digit_smith_layers_20261210.md). For each of the \(d\) independent exponent columns, the normalized grade at site \(j\) is the base-\(p\) fraction of the cyclic digit string, with denominator correction \(1-p^{-t}\). The grade \(D_j/(q-1)\) is the sum over these columns. No repair is needed iff all grades are at most \(r\). Conditioning on noninvariance changes this probability by \(o(1)\), since the invariant sector has relative size \(O(1/(q-1))\).

Truncate every rotated fraction to its first \(L=\lceil3\log_p d\rceil\) digits. This changes each grade by at most \(O(dp^{-L})=o(1)\), uniformly, even though \(t\) is exponential. The \(d\) summands of any one truncated grade can be coupled to independent continuous uniforms on \([0,1]\) by filling their remaining digits, with the same deterministic error. Therefore its exceedance probability at \(r\), and at \(r+o(1)\), is
\[
 p_d\sim\frac{\exp[-d I(r/d)]}{\lambda_d\sqrt{2\pi d\sigma_d^2}}.
\]
To see this prefactor, tilt the continuous uniform distribution at its mean \(r/d\): the tilted sum has density \(1/\sqrt{2\pi dK''}\) asymptotically at each fixed overshoot, uniformly \(O(d^{-1/2})\); integration of \(e^{-\lambda y}\) for \(y\ge0\) gives \(1/\lambda\). These local CLT statements follow by standard Fourier inversion for the tilted bounded continuous density: its transform decays as \(O(1/|\xi|)\), has absolute value strictly below one off the origin, and has the Gaussian expansion near zero, all uniformly for tilts in a compact interval. Changing \(r\) by \(o(1)\) changes the exponential factor by \(1+o(1)\). Expanding \(I(r/d)\) around \(\alpha_d\) now gives \(t p_d=e^{-x_{d,r}}(1+o(1))\).

Truncated grades at circular distance at least \(L\) have disjoint digit supports. For a pair at distance \(1\le h<L\), take the orientation in which successive sites acquire fresh most-significant digits. Tilt the \(d\) summands at the earlier site by \(\lambda_d\). Under this tilted law the mean of the later site's summand is at most
\[
 \frac12+p^{-h}(\alpha_d-\tfrac12)+O(p^{-L}),
\]
because the newly inserted \(h\) digits are independent of the first tilt; the shifted surviving old fraction has weight \(p^{-h}\), and the discarded tail is uniformly \(O(p^{-L})\). This is separated below \(r/d\) by a fixed positive margin uniformly in \(1\le h<L\), as \(\alpha_d\to\alpha_\kappa>1/2\). Independence across the \(d\) columns and Hoeffding's bound then give a conditional exponential price \(e^{-c d}\) for the second exceedance. Undo the tilt on the first exceedance, bounding its likelihood there by \(\exp[-d I(\alpha_d)+O(\log d)]\) (the truncated moment-generating function differs from \(K\) by \(O(p^{-L})\)). Thus
\[
 \Pr(\text{both exceed})\le t^{-1}d^{O(1)}e^{-cd}
\]
uniformly over these neighboring pairs. No assumption of independent rotations was made.

## Poisson threshold

Divide the circular sites into blocks of length \(d^2\) separated by gaps of length \(L\), and discard a final seam of at most \(O(d^2+L)\) sites. The blocks are independent for the truncated process. The expected number of exceedances in the discarded sites is \(o(1)\), since their fraction tends to zero and \(t p_d=O(1)\). For the retained blocks, the sum of probabilities of unordered pairs of exceedances inside one block, summed over blocks, tends to zero: close pairs contribute at most \(tL\) times the exponential two-site bound, and distant pairs contribute \(O(td^2 p_d^2)=o(1)\). Thus the sum of individual block-hit probabilities is \(t p_d+o(1)\), while their maximum is at most \(d^2p_d=o(1)\). Independence gives probability \(\exp(-tp_d)+o(1)\) of no hits. The deterministic truncation error is absorbed by bracketing with thresholds \(r\pm o(1)\), whose marginal asymptotics agree. This proves the lattice Gumbel formula.
