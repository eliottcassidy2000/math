# Central rank as an alternating signal in tournament gains

2026-12-02. First pass of the overnight session. An exact analytic-rank readout, a signed-Collatz cycle projector, and limits of the transfer. Neither BSD nor Chan–Pak is proved. Builds on [the fixed-height GRH tournament streams](../automorphic_grh_tournament_chern_20261202/README.md), [fixed-cycle single-arc gains](../path_cycle_arc_gain_spectra_20261202/README.md), and [the older signed Collatz coherence work](../collatz_coherence_20260930_trichotomy_hexagon_motifs.md). For BSD and its normalization see [Wiles's problem description at Clay](https://www.claymath.org/millennium/birch-and-swinnerton-dyer-conjecture/).

## BSD sees a boundary mode, while GRH sees interior poles

Let E/Q be an elliptic curve and use its modular L-function in the unitary normalization, so the arithmetic central point s=1 is now s=1/2. Set τ=0 in the previous coefficient stream, fix real a>1 and d=2a−1. Coefficients C_n are real. Write r_a for the analytic rank. In the Cayley disk the central zero is at z=−1. If C(z)=∑_{n≥1} C_n z^{n−1} as a germ, then
\[
 C(z)=\frac d z\left[g\!\left(a+\frac{dz}{1-z}\right)-g(a)\right],
 \qquad
 \lim_{u\uparrow1}(1-u) C(-u)=-4r_a.
\]
The second assertion uses meromorphic continuation, not convergence of the Taylor series up to that point. Indeed the argument of g differs from 1/2 at z=−u by d(1−u)/(2(1+u)); its logarithmic derivative has singular part r_a/(s−1/2). The other terms are bounded in a neighborhood of the central point. This is unconditional with the same analytic setup as the preceding construction: off-line poles can shrink the Taylor radius but do not alter the meromorphic continuation near z=−1.

Let h_n be the integer sent to the real gain stream, so it is the signed Hamiltonian-path change divided by two and |h_n−C_n|≤1. Set H(z)=∑ h_n z^{n−1} as a germ. Then H−C extends holomorphically to the entire open disk by its bounded coefficient power series. In particular H has meromorphic continuation to the disk with the same interior poles as C, and on its negative radius
\[
|(1-u)(H-C)(-u)|\le1.
\]
Therefore the nearest integer to \(-(1-u)H(-u)/4\) is exactly r_a for all u sufficiently near 1. **Fixed bounded rounding does not erase analytic rank**, even if GRH is false. This is an exact statement about the infinite tournament stream; it is not a finite-data numerical continuation theorem. For example, bounded toy streams can agree with zero for their first M entries and then contribute an arbitrary central pole via \(-4r(-z)^M/(1+z)\), so this abstract argument supplies no universal finite prefix length.

On GRH there is an easier finite statistic. At τ=0 the central zero contributes −4r_a(−1)^{n−1} to C_n. Every other zero on the line gives a distinct unit-circle mode. Hence
\[
-\frac1{4N}\sum_{n=1}^N(-1)^{n-1}h_n
=-\frac1{8N}\sum_{n=1}^N(-1)^{n-1}\Delta H_n
=r_a+O_E(N^{-1})+\epsilon_N,\qquad |\epsilon_N|\le1/4.
\]
The O bound follows by summing each noncentral geometric series and using ∑ m_ρ/(|\gamma|\sqrt{(a-1/2)^2+\gamma^2})<∞ over noncentral ordinates. There is a positive gap from zero to the nearest noncentral ordinate in a fixed curve; the tail is summable. Thus simple nearest-integer rounding of the alternating statistic recovers r_a eventually under GRH. The imaginary stream is unnecessary for this real-place elliptic readout. Over a general unitary representation, conjugation gives \(C_{n,\tilde\pi}(-\tau)=\overline{C_{n,\pi}(\tau)}\) with conjugation-compatible pole clearing: the real rail is unchanged and the imaginary rail changes sign.

This decodes analytic rank only. BSD asks for equality with Mordell–Weil rank (and a leading-coefficient formula in its stronger form). A prime certificate can establish independence of a named list modulo 2 under its hypotheses, but cannot by itself exclude further rational directions.

## Which signed Collatz cycles can supply the alternating clock?

Define \(T_\pm(x)=x/2\) on evens and \((3x\pm1)/2\) on odds. The exact relation is \(T_+(-x)=-T_-(x)\); negation is not a conjugacy of T_+ to itself. A signed gain is reversed by exchanging the before/after boards. Simply taking both tournament converses does not negate the gain, since converse preserves Hamiltonian-path counts.

Let P be the permutation advance on a Collatz cycle of length l. The alternating average \(N^{-1}\sum_{k=0}^{N-1}(-1)^k P^k\) converges to the projection onto the eigenvalue −1, of rank one if l is even and zero if l is odd. This is a finite cyclic geometric series, or equivalently the consistency condition for assigning alternating signs at the actual visited states. Thus the positive shortcut cycle (1,2) provides the alternating clock intrinsically. The three displayed negative cycles of lengths 1,3,11 do not; append an independent parity bit, toggled each step, to lift each odd cycle to a cycle of twice its length. This is a proved exact implementation difference on these known components, not a classification of all signed integer cycles. See [Lagarias's signed dynamics discussion](https://www.impan.pl/shop/publication/transaction/download/product/82190.pdf).

More generally a Fourier weight \(\bar\zeta^k\), with \(\zeta=e^{2\pi i j/l}\), selects that eigenphase on a cycle. Under GRH, applying the same weight to C_n (using k=n−1) selects only a zero with \(w_\rho=\zeta\), that is \(\gamma=\tau-(a-1/2)\cot(\pi j/l)\) for j≠0. The central zero requires j/l=1/2 at height zero. Noncentral weights can have much smaller residues, so fixed unit rounding need not preserve those multiplicities. In this language a Collatz cycle is an available timing device, not a source of zeros or a reason for rank equality.

## What transfers to Chan–Pak and what does not

Every observation above is an ordinary path-count *difference* on an actual single-arc flip, even with a unique Hamiltonian cycle preserved. This is deliberately separate from the absolute path-count spectrum. An alternating average supplies a sign-sensitive observable but still cannot force either endpoint of any move to a prescribed odd target. The best next physical test is to preserve the phase clock while controlling an endpoint, or to prove that a proposed fixed-cycle compiler cannot carry both. On the analytic side, an effective continuation or direct local Euler-factor realization is the missing step if one wants more than a boundary readout.

Replay: node replay.js checks the four cycle lists and their alternating returns and tests an exact rational continuation example with an interior pole and bounded coefficient error.
