# Both exponentially rare tails of the rotated Smith transition

The Gaussian crossover around half rank has two different large-deviation mechanisms. Above half rank an address still needs a mark when **one** rotated grade makes a rare excursion. Below half rank an address escapes repair only if **all** rotations pay together. The integer residue constraint leaves an explicit constant in both tails, not just a negligible parity convention.

Fix \(q=p^t>2\) and let \(d\to\infty\), \(r=\lfloor\alpha d\rfloor\), \(\alpha\in(0,1)\setminus\{1/2\}\). Choose a uniformly random exponent vector \(b\in[0,q-1]^d\), conditioned on noninvariance \(\sum b_i\not\equiv0\bmod(q-1)\). Use the complementary [rotated Smith formula](artin_extension_field_marks_rotated_digit_smith_layers_20261210.md): a mark is needed iff some rotated sum \(D_j>r(q-1)\). Let \(K_v(\lambda)=\log(v^{-1}\sum_{\ell=0}^{v-1}e^{\lambda\ell})\) and \(I_v(x)=\sup_\lambda(\lambda x-K_v(\lambda))\).

For \(\alpha>1/2\), the probability that a mark is still needed has exponent \(I_q(\alpha(q-1))\), with prefactor of order \(d^{-1/2}\). For \(\alpha<1/2\), the probability that no mark is needed has exponent \(tI_p(\alpha(p-1))\), with prefactor of order \(d^{-t/2}\). The formulas below give the constants, using the actual integer \(r\) in the exponent. All statements refer to the elementary-abelian mark lattice.

## Above half rank: a unique active rotation dominates

Set \(x_d=r(q-1)/d\), \(\lambda_d>0\) by \(K'_q(\lambda_d)=x_d\), and \(\lambda=\lim\lambda_d\). Then
\[
 \Pr(\text{mark needed}\mid\text{noninvariant})
 \sim \frac{t(q-1)}{q-2}\,
 \frac{e^{-dI_q(x_d)}}{\sqrt{2\pi d K_q''(\lambda_d)}}\,
 \left(\frac{e^{-\lambda}}{1-e^{-\lambda}}
       -\frac{e^{-(q-1)\lambda}}{1-e^{-(q-1)\lambda}}\right).
\]
For one rotation use exponential tilting of the iid uniform exponents. The threshold \(r(q-1)\) is a multiple of \(q-1\). An overshoot \(j\ge1\) contributes the tilted central local mass times \(e^{-\lambda_d j}\); noninvariance excludes exactly the overshoots divisible by \(q-1\). The uniformly bounded tilted local CLT estimate \(O(d^{-1/2})\) and the geometric weights justify summation, giving the difference of geometric series. Conditioning multiplies by an asymptotic factor \((q-1)/(q-2)\): for one exponent the Fourier coefficients modulo \(q-1\) at nontrivial characters are exactly \(1/q\), so the invariant probability is \(1/(q-1)+(1-1/(q-1))q^{-d}\).

To see why the different active rotations add without overlap at leading order, express one exponent's \(t\) base-\(p\) digits as independent uniforms. The unique relative-entropy minimizer for one rotated tail is its positive exponential tilt. Under that tilt the marginal digit means strictly increase with their weights \(1,p,\ldots,p^{t-1}\). Every different cyclic rotation has strictly smaller expectation by the strict rearrangement inequality. It therefore misses the threshold \(x=\alpha(q-1)\) under this same minimizer. By the finite-alphabet large-deviation principle, a simultaneous exceedance by two distinct rotations has a strictly larger entropy cost: the compact constrained set excludes the unique minimizer. Their intersections are exponentially smaller. This proves the factor \(t\). When \(t=1\), the overlap argument is vacuous.

## Below half rank: the full integer cone contributes

Set \(y_d=r(p-1)/d,\ \theta_d<0\) by \(K_p'(\theta_d)=y_d\), and \(\theta=\lim\theta_d\). Let \(W\) be the \(t\times t\) matrix with rows the cyclic rotations of \((1,p,\ldots,p^{t-1})\) in the order used for the \(D_j\). Define the lattice set
\[
 \mathcal C=\{z\in\mathbb Z^t:Wz\le0\ \text{coordinatewise},
                                  \ (Wz)_0\not\equiv0\bmod(q-1)\}.
\]
Then
\[
 \Pr(\text{no mark needed}\mid\text{noninvariant})
 \sim \frac{q-1}{q-2}\,
 \frac{e^{-dt I_p(y_d)}}{(2\pi dK_p''(\theta_d))^{t/2}}\,
 \sum_{z\in\mathcal C} e^{-\theta\sum_j z_j}.
\]

Indeed, write \(U_j\) for the sum of the \(j\)-th digits over all \(d\) coordinates. The \(t\) sums are independent. Center them at \(r(p-1)\) and call their displacement vector \(z\). Since all rows of \(W\) sum to \((q-1)/(p-1)\), the no-mark event is just \(Wz\le0\), with the displayed congruence excluding the scalar-invariant modes. Tilt **every** digit by the same negative parameter \(\theta_d\). For each fixed \(z\) the product local CLT at the tilted mean gives the stated Gaussian prefactor and the exponential displacement weight. This sum is absolutely convergent: the circulant \(W\) is invertible (its Fourier eigenvalues are the geometric sums \((1-p^t)/(1-p\omega)\) up to cyclic order), and for \(Wz\le0\), the norm of \(z\) is bounded by a constant times \(-\sum_j z_j\). The last fact follows by summing the nonpositive coordinates of \(Wz\), whose column sums are all the same positive number, and applying \(W^{-1}\). Thus the negative tilt gives geometric domination on the cone, uniformly for large \(d\). The set is nonempty: \(z=-e_j\) satisfies the inequalities and its first-coordinate image is a negative power of \(p\), not \(0\bmod(q-1)\) for \(q>2\). Dominated convergence proves the prefactor. This also explains why the no-mark event uses all \(t\) digits as independent tilted constraints, rather than one marginal exponent.

The local CLT bounds used here follow directly by Fourier inversion for a span-one finite alphabet: the characteristic function is bounded below 1 off a neighborhood of zero and has a uniformly nondegenerate Gaussian expansion near zero for tilt parameters in a fixed compact interval. Thus the integer shifts, including the excluded congruence classes near the boundary, are controlled without a continuum approximation of the lattice.
