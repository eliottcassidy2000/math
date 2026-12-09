# The weighted 24p/25 sign: a 7–24–25 kernel, an explicit cutoff, and the archive trail

This follows the [aliquot double-null](aliquot_220_820_double_null_log_zeta_20261209.md), the [5/4 cutoff](rh_5_4_prime_knot_explicit_cutoff_20261208.md), and the [24 archive](twenty_four_breadth_first_atlas_20261207/README.md). It uses [the independently checked Lean proof of ordinary RH](https://math.mit.edu/~drew/shortgrh/) as input to the affirmative arithmetic statement. The sign criterion itself is equivalent to ordinary RH; no independent arithmetic proof or general automorphic theorem is claimed.

## 1. The exact signed rows and the 7–24–25 hinge

Let \(A(X)=\sum_p(X-p)_+\log p\), \(S_2(X)=\sum_q(X-q^2)_+\log q\), and \(A_m=A-mS_2\). “Prime row \(1\), prime-square row \(-9\)” means \(m=9\) here. Relative to the full von Mangoldt ramp this removes **ten** square layers, since that ramp already carries \(+1\) on squares. Put \(\eta=m+1\), \(a=25/24\), and
\[
D_m(X)=A_m(aX)-a^2A_m(X).
\]
At \(X=24p/25\) for prime \(p\), set
\[
w_p(v)=
\begin{cases}
49v-24p,&v\le24p/25,\\
576(p-v),&24p/25<v\le p,\\
0,&v>p.
\end{cases}
\]
Then \(576D_m(24p/25)=\sum_q[w_p(q)-m\,w_p(q^2)]\log q\). The low slope is **literally** \(25^2-24^2=7^2=49\). This is the Pythagorean triangle in the inequality itself. It is not borrowed from a numerically nearby example. The sign is a comparison of integer products with shared prime labels; deleting a row changes the comparison.

The low-band exponent for an odd prime \(q>3\) with \(q^2\le24p/25\) is \(q-m\bmod24\), using the [involution modulus](../../01-canon/theorems/THM-484-involution-modulus-24.md), \(q^2=1\bmod24\). At \(m=9\) this is exactly the palette of eight even, nonzero-mod-3 residues. The \(2\)-adic buckets have counts \(4,2,2\) for valuations \(1,2,\ge3\), as in the [paired Collatz rows](signed_collatz_rows_56_19_escape_20261204/README.md). This holds for any odd \(m\equiv0\bmod3\), so it is a true residue map. It does not decide the real product's sign. The cheaper \(m=4\) proved below does not preserve the same palette. At \(q=2\), for large \(p\), the exponent is \(24(m-1)p+98-196m\), never zero for \(m=9\) or 4 and integer \(p\). Hence there are no ties at these large knots.

## 2. Smaller negative weight, and an explicit range

By the integrated explicit formula the square term contributes
\[
\frac{D_m(X)}{a^2X^{3/2}}
 =\frac{2\eta}{3}(1-u)
  +\sum_\rho\frac{(1-u e^{i\gamma\log a})X^{i\gamma}}{\rho(\rho+1)}
  +\text{error},\qquad u=a^{-1/2}=\sqrt{24/25},
\]
on RH. The all-zero phase-blind bound is \((1+u)C\), \(C=2+\gamma_E-\log(4\pi)\). Already \(\eta=7\) exceeds it (hence square coefficient \(-6\) works). For the requested \(m=9\) the asymptotic margin before the explicit error is \(>0.04324\) in this normalization.

**Five marked positive ordinates suffice for \(m=4\)**. Use the [verified ordinate table](https://www.lmfdb.org/zeros/zeta/) with radius \(0.001\) about \(g=14.135,21.022,25.011,30.425,32.935\). Bound each pair by
\[
\frac{2\sqrt{(1-u_-)^2+4u_+\,[|\sin(g L_-/2)|+0.000021]^2}}
 {(g-0.001)^2},
\]
with \(u_-=0.97979589,\ u_+=0.97979590,\ L_-=0.04082199\) and \(L_-<\log a<0.04082200\). The low sum is \(<0.017230\) (sine Taylor enclosures suffice). The selected mass in \(C\) is \(>0.0217176\), from \(\sum 2/((g+0.001)^2+1/4)\). Consequently the total absolute budget is \(<0.065684\), whereas \(2\eta(1-u)/3>0.0673469\) at \(\eta=5\). The resulting gap is \(>0.00166\).

For an explicit cutoff, write \(A_m(X)=X^2/2-\tfrac23\eta X^{3/2}-\sum_\rho X^{\rho+1}/(\rho(\rho+1))+E_\eta(X)\). For \(X\ge10^{24}\),
\[
\frac{|E_\eta(X)|}{X^{3/2}}\le
 30X^{-1/2}+
 \eta\left(6\cdot10^8 X^{-3/2}+\frac{\log^2 X}{40\pi X^{1/4}}\right)
 +3X^{-1/6}+3(\log_2 X)X^{-1/4}.
\]
The \(30X\) bound is the elementary remainder of the integrated explicit formula, as detailed in the earlier cutoff. For the square row integrate [Schoenfeld's bound for \(\theta\)](https://www.ams.org/mcom/1976-30-134/S0025-5718-1976-0457374-X/S0025-5718-1976-0457374-X.pdf) at \(\sqrt v\) above \(599^2\). Below it use \(|\theta(y)-y|\le4y\). For the cube row use \(3X^{4/3}\); for fourth and higher powers use \(3X^{5/4}\log_2 X\). Here \(\theta(y)\le3y\) follows by summing dyadic binomial bounds up to the next power of two: \(\theta(2^k)<2(\log2)2^k\) by \(\binom{2^j}{2^{j-1}}\) and \(2^k<2y\) away from the dyadic endpoint.

At \(X=10^{24}\) twice this normalized error is \(<0.001322\) for \(\eta=5\), and \(<0.00157\) for \(\eta=10\); every term is decreasing thereafter. It bounds the error from both heights in the normalized \(D_m\). Thus **both \(m=4\) and \(m=9\) have positive sign for every \(X\ge10^{24}\)** from the checked RH theorem. In particular this holds at every \(24p/25\) with \(p\ge(25/24)10^{24}\). The proof does not use a census of prime knots up to the cutoff.

For context, as \(a=e^h\downarrow1\), the absolute zero budget \(\sum_\rho |1-e^{-h/2+i\gamma h}|/|\rho(\rho+1)|\) is of order \(h\log^2(1/h)\), using the standard zero count. Split at \(|\gamma|=1/h\) for the upper bound and use \(|\sin(h\gamma/2)|\gg h|\gamma|\) below that cutoff for the lower. Thus this strategy scales with square weight of order \(\log^2(1/h)\), rather than the order \(1/h\) phase-blind weight. This is the order of the absolute budget, not a lower bound on the true best arithmetic weight.

## 3. Why checking one family still proves the converse

The prime-square series is holomorphic for \(\Re s>1/2\) after the ramp Mellin transform. Thus it adds no pole above the line, and it cannot erase a pole of the prime term there. The multiplier \(a^{s+1}-a^2\) cancels the principal pole but no off-line zero in the critical strip. The Landau argument from the [prime-area note](rh_one_sided_prime_area_mobius_quartic_20261208.md) remains valid if \(D_m(X)\ge-KX^{3/2}\) eventually.

One cannot reuse bare concavity: the negative square row adds upward corners at square addresses. Instead, between neighboring prime-label knots \(p/a\) at distance \(\ell\), there are \(O_a(\ell+1)\) possible prime or prime-square corners (the bases are distinct integers in each of four fixed families). The derivative total variation there is \(O_{a,m}((\ell+1)\log X)\). The chord error is therefore \(O_{a,m}((\ell+1)^2\log X)\). By [Guth–Maynard](https://arxiv.org/abs/2405.20552), \(\ell=O(X^{17/30+\epsilon})\), making it \(o(X^{3/2})\). Eventual nonnegative sign at just \(24p/25\) implies the buffered real inequality, and hence RH. In fact liminf and limsup of the normalized readout agree on the full line and that rail, by the same two-sided chord estimate.

## 4. The 24/25 survey: what moved, what stayed, what could transfer

The December atlas indexes over 600,000 whole-token hits (many are dates or data) and thousands of linked documents. I used it as a hub, not as a claim to have manually read each hit. This follow-up searched exact ratios and spelled forms, then explored adjacent mechanism names across earlier packets and source references. Two closing rounds over hinge, sinc, Pell, Collatz, lattice, and weighted-square aliases produced repeats, empty lanes, or unrelated numeric substrings in the sampled results. This is saturation of the bounded archive walk, not of all private history.

| Archive scene | Exact surviving mechanism or useful negative control |
| --- | --- |
| [The old consecutive-leg Gaussian lift](leg7_micro_boundary_gaussian_divisors_20261204/README.md) and [level-11 local factors](level11_prime_area_2_3_11_20261204/README.md) | \((3,4,5)\) squares as a Gaussian rotation to \((7,24,25)\); \(7\) and \(21\) select different odd-leg rails and \(220/20=11\). Only the squared-gap identity enters the prime kernel. |
| [The half-lattice 49/443 charts](chanpak_49_443_half_lattice_angular_rails_20261203/README.md) | \(49=2\cdot24+1\), and \((2+i)^4=-7+24i\) gives the primitive angle of hypotenuse 25. The half-lattice marks adjacent addresses; it does not turn 49 itself into a primitive hypotenuse. |
| [Signed square hinge](marked_24_fork_aliquot_and_signed_hinge_20261207/README.md), [K3 outer-Picard route](session60_six_seven_geometry_20261025/outer-picard/LOWER_BOUND.md), [prime-reflection route](triangular_29_16_prime_transport24_20261201/README.md) | Three explicit presentations of the same gap: \((-1,5,-7)^2=(1,25,49)\); doubling the marked point on \(Y^2=u(u^2-36)\) gives center \(4u(2Q)=25\) and gap 24; a square-reflection word translates by \(-24\), identity mod 24 but order two mod 48. None is the zeta zero reflection. |
| [Pell reset](session32_square_monster_20261023/PELL_ARRIVAL_CLOCKS.md), [attachment atlas](twenty_four_attachment_relays_20261207/README.md), [CRT window](chanpak_tiling_viewpoint_20261123/SQUARE-WINDOW-CRT.md) | Arrivals 24 and 25 each have degree two, but replace square 25 by 49; the actual ear \(11-25-24\) breaks a saturation obstruction. Mod 144 recovers both finite graphs, then admits a false sum at 52. A count or residue alone does not entail extension. |
| [First 24 odd primes](prime24_boundary_and_hexagon_prism_20261126/README.md) and [shifted square wheel](chanpak_square25_dilation_20261123/BRACKETS.md) | Adjoining \(2\) or \(101\) yields distinct 25-vertex boards; the first square-bracket pattern forces \(q^2=9\bmod24\), while translated Chan–Pak exclusions are not actual periodic gaps. Both distinguish labels from counts. |
| [Moore/Wilson 125-address book](moore_125_wilson_paired_cells_20261201/README.md), [cyclotomic crossing](moore_fixed_order_spectra_20261124/SQUARE-REFLECTION-CROSSING.md) | 25 is a crossing degree in an equitable hypothetical degree-57 split; the symmetric affine chart has 25 diagonal ones. At a primitive order-25 root, a degree-at-most-24 coefficient vector that vanishes must repeat on the five residue fibers. That is exact structured cancellation, not loss of all ordinate phases. |
| [Niemeier/Leech half-swap](monster_24_pairing_20261125/MONSTER-NIEMEIER-PAIRED-GLUE.md), [23/24/25/26 lattice chain](joint_metagraph_dyadic_20261113/sporadic/BRIDGES.md), [25 ledger](analogy_reduction_atlas_20261025/LEDGER_15_25_MULTIPERFECT.md) | Golay parity extends 23 to 24; the Leech construction needs extra sum glue; adjoining the hyperbolic plane gives signature \((25,1)\), rank 26. The \(A_{24}\) frame shape is \(25\cdot1^{-1}\). Rank, signature and modular frame order are different quantities. |
| [Golay sextet/Pisano tetrahedra](pisano_figurate_golay_24_20261202/README.md), [Ramanujan/Pisano omission](ramanujan_omission_pisano_19_20261204/README.md) | \(\binom{24}{5}=759\binom85\) counts quintet ownership; the shorter divisor with 210 divisors retains the full omitted record's clock despite \(5040=24\cdot210\). The 25-prime-power component is still forced. Keep the actual lift, not just the period. |
| [Sun's 2–4–6–8 count](../../01-canon/theorems/THM-4028-sun-two-four-six-eight-average-order-criticality.md) | \(25/24=1+1/24\) is the cumulative exponent from the reciprocal-power volume. It yields a mean count, not pointwise support. Inverting an average scale is not the same as bounding missing sign witnesses. |
| [Collatz E14 audit](session122_sharp_periods_and_tail_extensions_20261031/audit_collatz/E14_AUDIT.md) | The exact blend \((24/25)(5/8)+\lambda_{12}/25\) retains a marked small correction. This is a valid blending mechanism in a finite layer, not a 24-out-of-25 prime success probability. |
| [Rooted Chan–Pak clock](chanpak_backbone_20261115/ROOTED_CLOCK.md) and [backward chains](chanpak_backbone_20261115/BACKWARD_CHAINS.md) | An actual word family has \(O(Y^{24/25})\) support; a different chain uses \(24/25\) as a contraction *constant*, not an exponent. This suggests a sharply specified transfer: a bounded-multiplicity landing map from negative prime knots to the first word family, with height distortion at most constant times \(Y\), would give the power saving in the [bad-knot criterion](rh_outgoing_4p5_knots_24_phases_20261208.md), which transfers to the weighted readout by the same Landau/derivative proof. No such map is known; matching residues or a common \(24/25\) is insufficient. |
| [LRC seven-comb charge](../../01-canon/theorems/THM-1226-gcd-period-projective-charge-obstruction.md) and [balanced-triple rung](lrc_triple_walk_scale_kps_S9.out) | A 25-vertex closed-low bank is a fixed reference plus 24 oriented ratios; \(24/25\) in the other calculation is a density share. They give a concrete reason to distinguish allowed types, compatible assignments, and absolute-height counts. |
| [Hurwitz 24-cell versus quartic defect](rh_5_4_prime_knot_explicit_cutoff_20261208.md) and [24 low zero phases](rh_twenty_four_filters_and_small_dilation_obstruction_20261208.md) | Vanishing signed fourth harmonic on the cell coexists with squared transverse defect 4. On zeta, low-phase filters preserve the square bias and cannot mask an off-line mode. The two acts of cancellation are mathematically different. |

The actual eventual sign and vanishing of the ordinary zeta quartic defect follow from the checked RH theorem. An arithmetic route that avoids invoking it would still need a new estimate, such as the bounded-multiplicity landing map above.
