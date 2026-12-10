# A power-gap anchor gives a real one-sided Riemann hypothesis criterion

The [universal anchored gap readout](anchored_metric_wheel_mellin_all_dirichlet_conductors_20261210.md) puts the target \(L\)-function in the Mellin numerator. A different local sieve weight puts a freely chosen target \(L\)-function in the **denominator** without requiring the target to be a square of another character. For zeta this gives a real one-sided physical-attenuation criterion, separate from the cutoff-axis test.

Let \(k\ge2\) be fixed, let \(\psi\) be a primitive Dirichlet character (including the trivial conductor-one character), and put \(B(t)=1/(e^t+1)\). Define
\[
G_{\psi,k}(t)=\sum_{d\ \mathrm{odd}}\frac{\mu(d)\psi(d)}{d^k}B(d^k t).
\]
This is exactly an anchored gap current with alternating marks on integer gaps and independent local weights
\[
G_{\psi,k}(t)=\sum_{n\ge1}(-1)^{n-1}e^{-nt}
   \prod_{\substack{p>2\\p^k\mid n}}\left(1-\frac{\psi(p)}{p^k}\right).
\]
For a finite prime cutoff the same identity holds with the product restricted to those primes and the dilation sum restricted to their squarefree products. Expand the local factors and use that odd \(d^k\) preserves the alternating sign; this is an exact identity before any limit. This is a deliberately different gate from the usual two-candidate wheel.

**Power-gap criterion.** For each fixed \((\psi,k)\), GRH for \(L(s,\psi)\) is equivalent to
\[
G_{\psi,k}(t)-G_{\psi,k}(0)
=O_\epsilon\left(t^{\,1-1/(2k)-\epsilon}\right)
\quad\text{for every }\epsilon>0.
\]
For \(\psi=1\), the current is real, and either eventual one-sided estimate at this scale for every \(\epsilon\) is already equivalent to RH. In particular at \(k=2\) the real observable is simply
\[
G_{1,2}(0)-G_{1,2}(t)
=\frac12\sum_{d\ \mathrm{odd}}\frac{\mu(d)}{d^2}
     \tanh(d^2t/2).
\]
A fixed sign on the centered observable is impossible; a one-sided bound allowing a positive envelope is a different target.

## Transform and equivalence

Absolute summability gives
\[
G_{\psi,k}(0)=\tfrac12\prod_{p>2}\left(1-\frac{\psi(p)}{p^k}\right),
\qquad
G_{\psi,k}(t)-G_{\psi,k}(0)=O(t^{1-1/k}).
\]
For the bound, split at \(d=t^{-1/k}\). Below it use \(B(d^kt)-B(0)=O(d^kt)\), and above it sum \(O(d^{-k})\).

Initially for \(\Re s>1\), Mellin transformation gives
\[
\boxed{\quad \mathcal M G_{\psi,k}(s)
=\frac{\Gamma(s)(1-2^{1-s})\zeta(s)}
{L(k(s+1),\psi)\big(1-\psi(2)2^{-k(s+1)}\big)}.\quad}
\]
The auxiliary factor at 2 has no zeros for \(\Re s>-1\). In \(-1<\Re s<0\), the numerator is nonzero: zeta has no trivial zeros there, by its functional equation, and the eta factor \(1-2^{1-s}\) only vanishes on \(\Re s=1\). Gamma has no zeros. Thus a nontrivial zero \(\rho\) gives an uncanceled pole at \(s=-1+\rho/k\), for complex and real characters, of either parity. For the principal character, the denominator's pole at \(k(s+1)=1\) just yields a zero of this Mellin transform.

Under GRH, shift Mellin inversion to any fixed line strictly right of \(-1+1/(2k)\) but left of zero. The reciprocal \(L\)-factor is polynomially bounded on the zero-free line, by the usual logarithm disk estimate, and the gamma factor supplies exponential decay. The pole at zero contributes the stated limit. Conversely an error of the displayed size makes the small-\(t\), constant-subtracted transform holomorphic in \(\Re s>-1+1/(2k)\); an off-line zero on the right contradicts that. Functional-equation symmetry gives the full claim.

## Real one-sided test for zeta

In the trivial-character case there are no real poles in \((-1,0)\): for \(0<\sigma<1\), \(\zeta(\sigma)=\eta(\sigma)/(1-2^{1-\sigma})<0\), because the alternating series \(\eta(\sigma)\) is positive. For \(\sigma>1\) zeta is positive. This also covers the pole at 1, which becomes a zero of the reciprocal. Apply the [nonnegative-transform argument](prime_wheel_mobius_sparse_edge_signed_oscillation_20261210.md) to \(C t^a\pm(G(t)-G(0))\) with \(a=1-1/(2k)-\epsilon\): if it is eventually nonnegative, any nonreal pole to the right of \(-a\) would force a real singularity there, which is impossible. This proves the one-sided criterion, and the same argument without an envelope shows arbitrarily late sign changes.

No prime randomness or actual prime-gap model is used. The remaining analytic problem is to prove the one-sided \(3/4-\epsilon\) envelope for the explicit hyperbolic-tangent sum; the identity itself neither proves RH nor assumes it.
