# Collatz power-of-two clock: uniform lift contraction and a Dirichlet GRH interface

**PROVED:** uniform second/fourth-moment contraction for the geometric Syracuse lift on primitive additive frequencies; an exact primitive-character readout for the actual prime-power stream; and countermodels to transferring the former bound from the clock alone. **Not a new proof of GRH.** The [character relay](dirichlet_grh_tournament_character_relay_20261208/README.md) records the existing Dirichlet GRH proof as an input and gives the equivalent arithmetic target. Nothing here passes automatically to arbitrary automorphic \(L\)-functions.

## Inheritance and live sidecars

- Anchor: [Dirichlet character relay](dirichlet_grh_tournament_character_relay_20261208/README.md) keeps the Mangoldt weight on marked prime-power walks. Its arbitrary-weight point mass is the hostile input.
- Niche: [Syracuse five mirrors, §§2–2b and audit](collatz_five_mirrors_20260929.md) give the exact geometric-exponent recurrence, distinguish levelwise energy from primitive maxima, and retain the absence of a one-step pointwise geometric Gauss gap. No claim about the conjectured no-descent rate is needed below.
- Wildcard: [marked GRH energy](grh_deterministic_frequency_marked_boards_20261208/ENERGY.md) integrates over real frequency with a zero-sensitive mark. The finite cyclic energy below is a different measure, over multiplicative residue clocks. Likewise the [first-prime jets](grh_positive_tournament_moments_prime_only_polynomial_samples_20261208.md) keep their arithmetic weight; pole geometry alone cannot supply the uniform bound.

The concurrent [dyadic transport and its lost modes](grh_collatz_dyadic_transport_20261208/README.md) supplies a complementary result: it mixes an **affine endpoint reading** for moduli prime to 6 and identifies the trivial dyadic component discarded by zero-mean parity contrasts. The argument below instead treats the excluded 3-primary modulus by a conductor-changing lift and directly measures the primitive multiplicative twists of the **untransported** prime stream. Neither result bounds those twists from unconditional transported mixing.

## 1. The full phase-twisted Syracuse lift has a uniform energy gap

Let \(Q=3^k\), \(N=\varphi(Q)=2\cdot3^{k-1}\), \(L=N/3\), \(k\ge2\), and \(e_Q(x)=\exp(2\pi i x/Q)\). The unit frequencies are exactly \(2^j\), \(j\bmod N\), because 2 generates \((\mathbb Z/3^k)^\times\). Use normalized counting norms. For a lower-level function \(f(j\bmod L)\), put
\[
 g(j)=e_Q(2^j) f(j\bmod L),\qquad
 (Tg)(j)=g(j-1),\qquad
 K=\sum_{a\ge1}2^{-a}T^a.
\]
The inherited recurrence is \(F_k=K g\) with \(f=F_{k-1}\), where \(F_k(j)=\widehat\mu_k(2^j)\) and \(\mu_k\) is the independent geometric-exponent Syracuse law. The triangle inequality on \(K\) alone loses the contraction. The new sidecar is the phase along the order-three subgroup \(1+3^{k-1}\mathbb Z/3^k\).

Indeed \(2^L=1+c3^{k-1}\bmod Q\), \(c\in\{1,2\}\). For \(\omega=\exp(2\pi i/3)\),
\[
 g(j+L)=\omega^{c(-1)^j}g(j).
\]
Since \(L\) is even, even shifts preserve this subspace \(\mathcal S_+\), whereas odd shifts send it into the orthogonal subspace \(\mathcal S_-\), whose phase is reversed. Orthogonality follows by summing on each fiber \(\{j,j+L,j+2L\}\). Both subspaces have zero fiber mean. This is not a pointwise Gauss-sum estimate.

Let \(V=(1-T^2/4)^{-1}g\), which stays in \(\mathcal S_+\). The exact geometric split is
\[
 Kg=\tfrac12 TV+\tfrac14 T^2V,\qquad
 \|Kg\|_2=\tfrac{\sqrt5}{4}\|V\|_2\le\tfrac{\sqrt5}{3}\|g\|_2.
\]
The sharp finite-level norm is \(\sqrt5/\sqrt{17-8\cos(2\pi/3^{k-1})}\). On each parity sequence \(T^2\) is a cycle of length \(3^{k-1}\); the twisted fiber condition keeps one nonzero congruence class modulo 3 on each parity. The eigenangle closest to zero is therefore \(2\pi/3^{k-1}\) in absolute value. The stated universal constant is approached as \(k\to\infty\).

There is also a fourth-moment bound. Normalize \(W=3V/4\); the resolvent defining \(W\) is an average of even shifts, so \(\|W\|_4\le\|g\|_4\). Then \(Kg=(2/3)TW+(1/3)T^2W\). On a three-point fiber the fourth-power average of the sum of opposite phase modes with central values \(A,B\) is \(|A|^4+4|AB|^2+|B|^4\); the first and second phase harmonics sum to zero. Cauchy–Schwarz in the mixed term gives
\[
 \|Kg\|_4^4\le (16+16+1)\|g\|_4^4/81= (11/27)\|g\|_4^4.
\]
At level one, the parity of a geometric exponent gives two probabilities \(2/3,1/3\), so each primitive Fourier coefficient has squared modulus \(1/3\). Consequently
\[
 \mathbb E_j|F_k(j)|^2\le\tfrac13(5/9)^{k-1},\qquad
 \mathbb E_j|F_k(j)|^4\le\tfrac19(11/27)^{k-1}.
\]
These are conductor-uniform **normalized moments**. The second/fourth-moment dimension losses in taking a maximum are not absorbed by these particular constants; no primitive maximum estimate or Collatz stopping claim follows.

Hostile control: deleting \(e_Q(2^j)\) deletes the two opposite fiber modes. On the full primitive space (zero fiber mean), the shift-only \(K\) has eigenvalue \(z/(2-z)\) at clock multiplier \(z\); at \(z=e^{2\pi i/N}\) its modulus is \(1-O(N^{-2})\). Thus the uniform gap is a property of the twisted lift range, not of arbitrary primitive rows or of their unsigned geometric shifts.

## 2. Exact readout on the same clock for Dirichlet prime cancellation

Take the actual relay weights \(w_X(n)=\Lambda(n)(1-n/X)\) for \(n\le X\), and define \(B(b)=\sum_n w_X(n)e_Q(bn)\) on units \(b\). Put \(D_kB=B-\frac13\sum_{H}B(bu)\), with \(H=\langle 2^{N/3}\rangle\). Equivalently it is the zero-fiber-mean projection on the power-of-two clock. Characters surviving \(D_k\) are exactly those of conductor \(Q\). Terms with \(3\mid n\) are constant on those fibers and disappear. For a primitive \(\chi\), change variables \(u=bn\) in the unit sum to obtain the clock Fourier coefficient
\[
 \frac1N\sum_{b\in(\mathbb Z/Q\mathbb Z)^\times}D_kB(b)\overline{\chi(b)}
   =\frac{\tau(\overline\chi)}{N} A_\chi(X),\qquad
 A_\chi(X)=\sum_{n\le X}w_X(n)\chi(n).
\]
Here \(\tau\) is the usual Gauss sum, of modulus \(\sqrt Q\) for primitive characters. Thus
\[
 \frac1N\sum_j |D_kB(2^j)|^2=\frac Q{N^2}\sum_{\chi\ {\rm primitive}\bmod Q}|A_\chi(X)|^2 .
\]

At fixed \(Q\), the bound \(O_{Q,\epsilon}(X^{1+\epsilon})\) for this normalized energy is equivalent to Dirichlet GRH for the primitive characters of conductor \(Q\): apply the [relay Mellin formula](dirichlet_grh_tournament_character_relay_20261208/README.md) to each coefficient, using the positive squared norm to recover every one. Conversely the known GRH prime-sum estimate gives this bound. For arbitrary \(q\), replace the one order-three average by the product of the commuting complementary averages over the kernels of \(G_q\to G_{q/\ell}\), \(\ell\mid q\) prime, on \(G_q=(\mathbb Z/q\mathbb Z)^\times\). This leaves precisely the conductor-\(q\) characters, and the same primitive Gauss identity holds. Nonunit terms vanish: if \(\ell\mid(n,q)\), the corresponding kernel fixes their additive phase. The conductor-one principal pole must be centered separately. One 3-power clock does not cover arbitrary conductors.

The transfer criterion is quantitative: if the **actual centered prime row** after projection were of the form \(K g+E\) with \(g\) in this twisted range and with independently bounded input/error of GRH size in normalized energy, §1 would give an exact contraction step. The Syracuse recurrence proves no such identity or bound for \(\Lambda\). Abstractly every primitive row can be tested, but the primitive space is the sum of the twisted range and its orthogonal partner. In particular assuming the prime row lies in just the first range without a prime-dependent argument discards half that space.

## 3. Two controls on uniformity

**Conductor amplification.** Fix a nonreal primitive \(\chi\bmod3^k\), \(k\ge2\), and put probability \(N^{-1}(1+\delta\Re\overline{\chi(b)})\) at each unit, \(0<\delta\le1\). The untwisted uniform-unit additive term is zero at primitive additive frequencies. The perturbation is a sum of two Gauss terms, so every primitive additive coefficient is at most \(\delta\sqrt Q/N\) in modulus, yet the \(\chi\)-moment equals \(\delta/2\). An \(O(Q^{-1/2})\) pointwise additive bound can therefore coexist with order-one multiplicative bias when \(Q\) grows. The Gauss factor in §2 is not a removable choice of normalization.

**Missing conductors.** The nonnegative weight \(1+\chi_5(n)\), for the quadratic character mod 5, has exactly the same 3-adic residue averages as constant weight on every complete period block of length \(5\cdot3^k\), by CRT. Its average against \(\chi_5\) on that block is \(4/5\), not zero. Even all 3-adic marginals do not determine other character streams for general weights. Neither control is a counterexample about primes.

**Next proof obligation.** The plane switches and power-of-two clock now provide a genuine normalized contraction and a literal prime readout. To derive an independent proof, one must produce a prime-specific decomposition or estimate for the conductor-projected \(\Lambda\) rows, uniform in height at each conductor, with quantitative control of any loss if conductors vary. The geometric gate, a finite cutoff, or the already-known GRH conclusion cannot serve as that independent estimate.
