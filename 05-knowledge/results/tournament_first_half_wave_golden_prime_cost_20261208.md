# A tournament harmonic probe that keeps every off-line zero visible

This continues the [square-mesh overdue cost](tensor_late_weight_square_mesh_golden_queue_20261208.md), [the signed relay / braid lift](straight_crossed_neutral_pythagorean_braid_relays_20261208.md), and the [positive tournament moments](grh_positive_tournament_moments_prime_only_polynomial_samples_20261208.md). The arithmetic carrier is the same fixed golden Hecke factor, with true first-prime coefficients \(b_p=(4\text{ or }-1)\log p\) at eligible primes and \(b_n=0\) elsewhere. Write \(S(x)=\sum_{n\le x}b_n\), \(C_-(X)=\int_1^X S(x)_-\,dx\). The results are a new exact test and compression, not an unconditional cancellation bound.

## 1. Encode a sequence as a marked tournament, then read correlations

Put a root \(r\) next to two labelled banks \(A_i,B_j\), with cyclic indices if using a circular window. Choose root signs \(x_i\) on comparison \(r\to A_i\) and \(y_j\) on comparison \(B_j\to r\); put \(z_{ij}\) on \(A_i\to B_j\). Each sign is \(+1\) if the indicated arrow holds, \(-1\) otherwise. Choose all within-bank comparisons arbitrarily. For the triple \((r,A_i,B_j)\), count a clockwise directed triangle as \(+1\), a counterclockwise one as \(-1\), and a transitive triple as zero:
\[
c(x,y,z)=\frac{x+y+z+xyz}{4}.
\]
On the eight literal tournaments obtained by flipping the three comparison families independently, take the three-way signed contrast, normalized as \(4\cdot 2^{-3}\sum_{\epsilon\in\{\pm1\}^3}\epsilon_1\epsilon_2\epsilon_3 c(\epsilon_1x,\epsilon_2 y,\epsilon_3 z)\). It is exactly \(xyz\). Summing over pairs therefore reads the full bilinear form \(x^\mathsf T Z y\). Integer weights can be replicated on ports, zero weights omitted, and real prime-log weights can be kept as named external scalars. This is an actual orientation construction; the output is a marked signed probe, not the unmarked triangle count or Hamiltonian path total.

Take \(z_{ij}=+1\) when \(j-i\equiv h\bmod M\) and \(-1\) otherwise. Half the sum of this reading and the all-ones reading extracts \(\sum_i b_i b_{i+h}\). Its cyclic Fourier transform is \(|\widehat b(k)|^2\) (either transform convention gives the same even power spectrum). A single bank with a rotation-invariant skew orientation would require opposite-lag signs; the two banks retain both ends of the same comparison and can encode even lag kernels. Signed clockwise versus counterclockwise is essential: the unsigned triangle indicator has only degrees zero and two, so the three-way contrast on it would be zero.

## 2. The natural modes of a directed prefix are half-waves, with no discarded mean

Let \(D\) be the backward difference on \(1,\ldots,N\) with \(S_0=0\), so \(DS=b\). Its squared singular values and normalized right/left singular vectors are
\[
\lambda_k=4\sin^2(\theta_k/2),\qquad
v_k(n)=\frac{2}{\sqrt{2N+1}}\sin(n\theta_k),\quad
u_k(n)=\frac{2}{\sqrt{2N+1}}\cos((n-\tfrac12)\theta_k),\quad
\theta_k=\frac{(2k-1)\pi}{2N+1}.
\]
Indeed \(D^\mathsf T D\) has diagonal 2 except the final 1, off-diagonals \(-1\), and the boundary conditions are \(v(0)=0,\ v(N+1)=v(N)\). Apply the sine addition law; \(Dv_k=\sqrt{\lambda_k}u_k\). Compare [Strang on cosine transforms and boundary conditions](https://epubs.siam.org/doi/10.1137/S0036144598336745). The pinned left endpoint matters: using a periodic FFT on prefixes without retaining the mean would drop real cost.

Thus there is an exact prefix-energy budget
\[
\sum_{n=1}^N S_n^2=\sum_{k=1}^N\frac{|\langle b,u_k\rangle|^2}{\lambda_k}.
\]
For the golden stream \(\|b\|_2^2\ll N\log N\) by Chebyshev. Modes \(k>K\) contribute at most \(O(N^3\log N/K^2)\), with no cancellation used. Taking \(K\asymp\sqrt{N\log N}\) pays this tail at energy \(O(N^2)\), and Cauchy–Schwarz pays its contribution to overdue cost at \(O(N^{3/2})\). The remaining modes cannot be paid merely by a bound on input energy. For arbitrary sequences one mode cannot determine the rest. The arithmetic poles make a stronger reduction possible here.

## 3. The lowest half-wave alone is sufficient for this L-function

Set \(a=\pi/2\) and
\[
F(X)=\sum_{n\le X} b_n\cos(a n/X).
\]
Up to the common singular-vector normalization, this is the first discrete mode above with absolute error \(O(1)\): the two angles differ by \(O(1/N)\) uniformly in \(n\), and \(\sum_{n\le N}|b_n|\ll N\). The same error compares integer and neighboring real \(X\), using the vanishing of the taper at the cutoff. In fact each \(F(N)\) can be read as a nonnegative linear combination of **prefix-gated** marked tournament readings, since the taper is decreasing and its endpoint is zero.

Let \(B(s)=\sum b_n n^{-s}\). The Mellin transform of \(F\) is \(B(s)K(s)\), initially for \(\Re s>1\), with
\[
K(s)=\int_0^1 t^{s-1}\cos(at)\,dt
=\frac{a^2}{s(s+2)}
\left[1+\sum_{j\ge1} \frac{(-1)^j a^{2j}}{(2j+1)!}\,\frac{s+2}{s+2j+2}\right].
\]
Integration by parts gives \(a/s\int_0^1 t^s\sin(at)\,dt\); now expand sine. For \(\Re s>0\), every ratio in the bracket has modulus at most one and the total absolute coefficients are
\[
q=\sinh(a)/a-1<0.477.
\]
One elementary bound uses \(a^2<5/2\) and consecutive factorial ratios at least 20 past the first nonconstant term: \(q\le a^2/(6(1-a^2/20))<0.477\). Hence **the first half-wave has no Mellin zero anywhere in the right half-plane**. It is not simply thinning the event stream: it smooths with a kernel that cannot hide an off-line pole.

**Criterion.** For the golden factor, any of the following imply and follow from its GRH:
- \(C_-(X)=O_\epsilon(X^{3/2+\epsilon})\) for every epsilon;
- either fixed one-sided bound \(F(X)\le O_\epsilon(X^{1/2+\epsilon})\) or \(F(X)\ge-O_\epsilon(X^{1/2+\epsilon})\) for every epsilon;
- in fact the two-sided \(F(X)=O(\sqrt X)\).

To prove the new implication, if a zero with real part \(\beta>1/2\) exists then \(B(s)K(s)\) has a pole there, as the higher Euler terms are regular and \(K\ne0\). Choose \(\alpha\) between \(1/2\) and \(\beta\) and use the fixed orientation to make \(C X^\alpha\mp F(X)\ge0\). Its Mellin transform has the same pole but no singularity on the real ray above \(\alpha\), by the [golden real-nonvanishing lemma](golden_prime_seams_20261203/PRIME.md). This contradicts Landau's theorem for a nonnegative Mellin transform (for a primary number-theory application see [Diamond–Pintz](https://www.numdam.org/item/10.5802/jtnb.687.pdf)). Conversely the existing local mean-square estimate under the factor's GRH gives \(\int_1^X |S(t)|dt=O(X^{3/2})\). Integrate by parts: \(F(X)=(a/X)\int_1^X S(t)\sin(at/X)dt\), so \(|F(X)|=O(\sqrt X)\). These comparisons concern the actual arithmetic, not an arbitrary finite signal of the same support.

## 4. A log-time inverse: paid smoothing, not lost information

Write \(G(y)=e^{-y/2}S(e^y)\), \(H(y)=e^{-y/2}F(e^y)\), both extended by zero for \(y<0\). The causal convolution kernel for the map \(G\mapsto H\) is \(k(u)=a e^{-3u/2}\sin(ae^{-u})\) for \(u\ge0\). Its Fourier multiplier is \(sK(s)\) for \(s=1/2+i\xi\). The bracket in section 3 is the multiplier of \(\delta_0+\mathcal R\), where
\[
\mathcal R=\sum_{j\ge1}\frac{(-1)^j a^{2j}}{(2j+1)!}
 \left(\delta_0-2j\,e^{-(2j+5/2)u}1_{u\ge0}\,du\right).
\]
Since \(\|\mathcal R\|_{\rm TV}<2q<1\), inversion on the causal log line is the convergent signed-measure series
\[
G=\sum_{m\ge0}(-\mathcal R)^{*m}*
   \frac{1}{a^2}\left(\partial_y+\frac52\right)H.
\]
The identity holds distributionally and on exponentially weighted sup spaces with nonnegative growth exponent, where the causal convolution norms only decrease. This is an exact compression/reconstruction trade: averaging gains one log derivative, and recovery spends one. It does not bound that derivative. The proof in section 3 uses the Mellin poles to avoid demanding a derivative bound in the first place.

## 5. A finite stress test, not an asymptotic proof

Sieve through \(2^{22}\), take the coefficients at primes \(p\equiv1\bmod5\), and decide the split label by \(F_{(p-1)/5}\equiv0\bmod p\) (modular fast doubling). Float log weights are used only in this illustrative table. The last column retains the square of the cumulative signal, not the sum of squares of the jumps.

| \(X\) | \(F(X)/\sqrt X\) | \(C_-(X)/X^{3/2}\) | \(\int_1^X S(t)^2dt / X^2\) |
|---:|---:|---:|---:|
| 4,096 | -1.768692 | 1.269953 | 3.445668 |
| 16,384 | -0.642827 | 0.646970 | 0.744596 |
| 65,536 | 0.318774 | 0.335713 | 0.833454 |
| 262,144 | -1.684742 | 1.281013 | 3.289961 |
| 1,048,576 | -0.794886 | 0.977453 | 1.895789 |
| 4,194,304 | -0.363645 | 0.514233 | 0.764586 |

The first mode changes sign in this test, while overdue cost is always nonnegative; their equivalence is asymptotic and analytic, not a pointwise identity. Even a two-color mock stream of neutral total can force this mode to size \(X\) by putting all its plus weight in the first half and its minus weight in the second half. Thus no tournament incidence identity or low-mode count proves the bound automatically. The narrowed arithmetic task is to control one explicit, fixed-sign cosine sum over Fibonacci-labelled primes at every scale. Neither the finite stress test nor the tensor/linear compression does so unconditionally.
