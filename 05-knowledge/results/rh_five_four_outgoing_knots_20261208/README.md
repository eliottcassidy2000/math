# The five-four prime-area sign from 24 retained phases

**Theorem.** Let \(A(X)=\sum_{p\le X}(X-p)\log p\), \(F(X)=A(X)/X^2\). RH implies that for every real \(X\ge10^{60}\), simultaneously for every \(\lambda\ge5/4\),
\[
F(\lambda X)-F(X)>\frac{1}{6000\sqrt X}.
\]
In particular \(16A(p)-25A(4p/5)>0.01\,p^{3/2}\) for every prime \(p\ge(5/4)10^{60}\). The cutoff is deliberately conservative, not a claim of sharpness. Conversely eventual nonnegativity at all such prime knots (with any cutoff) already implies RH. Invoking the [checked RH theorem](https://math.mit.edu/~drew/shortgrh/) supplies these signs and the exact vanishing of the quartic-defect sum for the actual zeta function; the finite phase calculation alone is not an independent proof of RH.

## 1. Keep the phases that the old absolute bound threw away

Write \(r=\lambda^{-1/2}\), \(h=\log\lambda\), and let \(\rho_j=1/2+i\gamma_j\) list positive zero ordinates, with multiplicity. From the [prime-area explicit formula](../rh_prime_area_mobius_quartic_20261208.md), under RH,
\[
\sqrt X\,[F(\lambda X)-F(X)]
=\tfrac23(1-r)+2\Re\sum_{j\ge1}
   \frac{(1-r e^{i\gamma_j h})e^{i\gamma_j\log X}}{\rho_j(\rho_j+1)}
 +O(\delta(X)+r\delta(\lambda X)).
\]
The error bound is made explicit below. The leading \(2/3\) is exactly the removed prime squares. The fixed comparison phase is the chord \(1-r e^{i\gamma_j h}\); its squared length is \((1-r)^2+4r\sin^2(\gamma_j h/2)\). If all chords are charged at length \(1+r\), the bound cannot certify \(5/4\). So retain the first 24 actual chord lengths, and spend the uniform bound only on the tail:
\[
L_{24}(\lambda)=
\tfrac23(1-r)
-2\sum_{j\le24}\frac{|1-r e^{i\gamma_j h}|}
{\sqrt{(\gamma_j^2+1/4)(\gamma_j^2+9/4)}}
-(1+r)\!\left(C-2\sum_{j\le24}\frac1{\gamma_j^2+1/4}\right),
\quad C=2+\gamma_{\mathrm E}-\log(4\pi).
\]
The tail bound uses \(|\rho+1|\ge|\rho|\) and the all-zero identity for \(C\) on RH. The finite head comes from the [Platt/LMFDB zero table](https://www.lmfdb.org/zeros/zeta/) and [its rigorous provenance](https://www.lmfdb.org/zeros/zeta/Source), with the first 24 ordinates rounded and enclosed by radius \(10^{-6}\). We do not need independence of the ordinates.

The [rational replay](replay.py) proves \(L_{24}>0.0006\) at every point of the \(10^{-4}\) grid on \([5/4,4/3]\) with the endpoint \(4/3\) appended; the smallest certified grid margin is approximately \(0.0006343074\), at \(5/4\). The tail constant in parentheses is nonnegative and at most \(C\). Each chord changes with \(\lambda\) at speed at most \(\gamma_j+1/2\); thus the full margin is Lipschitz with constant
\[
(2/3+C)/2+24(2/14+1/196)<4,
\]
since every \(\gamma_j>14\). This proves \(L_{24}(\lambda)>0.0002\) throughout the continuum. The replay uses rational atanh/Taylor bounds and directed integer square roots, not floating point decisions. For \(\lambda\ge4/3\), the [previous phase-blind estimate](../rh_nine_fourths_sparse_hankel_prime_knots_20261208.md#3-the-43-threshold-works-uniformly-with-exact-rational-knots) gives a margin exceeding \(0.0031\). The smallest tested phase margin is not asserted to be the globally sharp transition.

## 2. Make “sufficiently large” effective

For \(X\ge2\) the integrated explicit formula for \(\psi\), normalized by \(X^2\), has archimedean/trivial-zero remainder of absolute size at most \(8/X\) on RH. To bound it directly, integrate the ordinary \(\psi\) explicit formula from 2: the value \(A_\psi(2)=0\) fixes the constant, the main-term endpoint has size 2, the zero endpoint is at most \(C\,2^{3/2}<1\), and \(\log(2\pi)<2\) and \(-\tfrac12\log(1-t^{-2})<1\) for \(t\ge2\).

For the prime-square contribution,
\[
S_2(X)=\int_1^{\sqrt X}2t\,\theta(t)\,dt.
\]
Use \(|\theta(t)-t|\le100\sqrt t\log^2(2t)\) for \(t\ge1\): [Schoenfeld's Theorem 10](https://www.ams.org/mcom/1976-30-134/S0025-5718-1976-0457374-X/S0025-5718-1976-0457374-X.pdf) is much stronger above 599; below 599 the bound follows from \(0\le\theta(t)\le t\log t\) and \(\sqrt{599}<25\). Hence \(|S_2(X)-(2/3)X^{3/2}|\le 2/3+80X^{5/4}\log^2(2X)\). For the higher powers, use \(\theta(u)\le u\log u\), at most \(\log X/\log2\) exponents, and \(p\le X^{1/3}\). Their contribution is at most \(2X^{4/3}\log^2(2X)\). We can therefore take an error in the normalized expression \(\sqrt X(F(X)-1/2)\) of absolute size at most
\[
\delta(X)=9X^{-1/2}+80X^{-1/4}\log^2(2X)+2X^{-1/6}\log^2(2X).
\]
Each term decreases for \(X\ge10^{60}\), and \(\delta(10^{60})<10^{-5}\) (use \(\log(2\cdot10^{60})<140\)). The continuum margin minus \(2\delta(X)\) exceeds \(1/6000\). At the particular dilation \(5/4\) use the grid bound \(0.0006\) directly, so the margin exceeds \(0.00058\). As \(16A(p)-25A(4p/5)=16p^2[F(p)-F(4p/5)]\), this gives the stated \(0.01\,p^{3/2}\) lower bound.

## 3. The exact outgoing-knot target and its converse

At a prime \(p\), the knot inequality is precisely
\[
\sum_{q\le4p/5}(9q-4p)\log q+
16\sum_{4p/5<q\le p}(p-q)\log q\ \ge\ 0
\]
with \(q\) running over primes. There is one negative packet, below \(4p/9\). The difference \(A(5X/4)-(25/16)A(X)\) is concave between successive outgoing knots \(X=4p/5\); endpoint positivity implies positivity throughout. The [Landau transform argument](../rh_prime_area_mobius_quartic_20261208.md#1-doubling-really-is-equivalent-to-rh) then applies: the multiplier \((5/4)^{s-1}-1\) cancels the density pole but cannot cancel a nontrivial pole to the right of the critical line. This proves the converse from eventual signs **only** at the knots, with no prescribed positive margin.

The same argument explains why a finite verified height does not finish an independent proof. Even very high off-line zeros are amplified by \(X^{\Re\rho-1/2}\) as \(X\to\infty\). In the quartic version, with \(v=2+1/(\rho(\rho-1))\) and \(\Delta=-4(\Im v)^2\), the strip gives \(|\Im v|\le|\Im\rho|^{-3}\). Thus a verified zero-free off-axis range through height \(T\), such as [Platt–Trudgian's \(3\cdot10^{12}\)](https://arxiv.org/abs/2004.09765), implies \(\sum_\rho|\Delta_\rho|^2\ll T^{-11}\log(2T)\) by unit-height zero counting. This is a tail bound, not vanishing. Exact vanishing follows either from the known RH theorem or from a direct proof of the outgoing-knot sign.

## 4. What carried over from the archive sample

The search used a seeded sample of hits for torus knots, 24/Niemeier, four/five pentagons, Goldbach, and mirror work, then followed the nearest mathematical threads. The most useful transfers were:

* In [marked torus returns](../strong_blue_games_20261020f/torus.md), the common carrier retains the two windings, even where a length alone loses them. Here the phase comparison is \(e^{i\gamma\log5}/e^{i\gamma\log4}\): keeping the four-rail and five-rail phases until their quotient produces the chord saving. The winding \((4,5)\) and the real log flow must not be identified. The literal \((4,5)\) torus knot has Alexander degree \((4-1)(5-1)=12\) and roots of unity from [the two-rotation model](../frozen_flow_torus_knots_prime_codes_20261130/README.md); even taking its mirror doubles the degree to 24, but supplies no zeta ordinates.
* The [mirror-selector stable plane](../../../07-reflections/knot-torus-mirror-selector-stable-plane-opus-20260725.md), [five-position contact counts](../moore_even_odd_pentagon_20261202/CONTACTS.md), and [named quartet inversion](../four_vertex_pentagon_quartet_atlas_20261206/TRIANGLE-DECK.md) all retain labels before averaging. The same discipline here is “pair the conjugate zero, then take the chord norm”; replacing every labeled norm by \(1+r\) discards information needed for the 5/4 sign.
* The [braid modular-height result](../../../01-canon/theorems/THM-2646-braid-three-modular-central-pullback-and-full-twist-knot-fibre.md), [genus-five rank comparison](../catalan_torus_knot_fixed_field_20261129/RANK-AND-PLANE-KNOTS.md), [Niemeier half-swap](../monster_24_pairing_20261125/MONSTER-NIEMEIER-PAIRED-GLUE.md), and [genus-five restriction audit](../session27_repunits_lattices_20261022/session27-niemeier-audit/independent-restriction-audit.md) supply hostile controls: shared counts, finite phases, or equal dimensions do not identify objects. That is why the spectral tail was charged explicitly rather than assigned the structure of the 24 retained modes.

A literal torus formulation is available after RH: the logarithmic flow returns on the closure of \((e^{i\gamma_j y})_{j\ge1}\) in the product torus. Absolute convergence makes the normalized leading sign a continuous function there, and recurrence identifies its asymptotic lower envelope with the minimum on that closure. Minimizing over the full product torus gives the absolute-chord bound used above; it needs no torus-density or linear-independence assumption. This is the source of the usable geometric idea, not a claim that zeta is a torus-knot Alexander polynomial.
