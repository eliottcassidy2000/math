# Collatz × Rule 90: first surviving mixed gate at 27 and 127

**Proved:** a 2-adic mixed-response theorem for arbitrary parity tapes, and its exact application to normalized prime-gap parity. This is a transfer between two different lifts of the same binary kernel, not a proof of either Collatz or Gilbreath.

## Atlas and archive intake

I used the [marked K4 XOR / even-run restart](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/marked-k4-xor-and-gilbreath-even-block-restart.md) to separate parity from integer overflow. I reused the [Gilbreath Fermat tower](https://github.com/eliottcassidy2000/math/blob/1ba28ba43ce11056cf96f6d62bab5b40a98a0f26/05-knowledge/results/gilbreath_fermat_platonic_20260926.md) for the binary Pascal/Frobenius kernel, and the [ordered Collatz carry reservoirs](https://github.com/eliottcassidy2000/math/blob/1ba28ba43ce11056cf96f6d62bab5b40a98a0f26/05-knowledge/results/session319_arc_usage_and_signed_cycles_20261113/SIGNED_CLOCK_RESERVOIR.md) for why a good response coefficient does not discharge the native return condition. The [paid source 127](https://github.com/eliottcassidy2000/math/blob/1ba28ba43ce11056cf96f6d62bab5b40a98a0f26/05-knowledge/results/collatz_paid_exit_127_20261012.md) gives restricted actual exits; the [27 excursion/size-price note](https://github.com/eliottcassidy2000/math/blob/1ba28ba43ce11056cf96f6d62bab5b40a98a0f26/05-knowledge/results/collatz_generic_price_topology_20260927.md) tracks the cost of following a specified parity word. The [127# gap-20 wheel](https://github.com/eliottcassidy2000/math/blob/1ba28ba43ce11056cf96f6d62bab5b40a98a0f26/05-knowledge/results/gauss_gilbreath_gap20_sharp_wheel_lift_127_20261212.md) is about exact CRT survivor graphs, not Pascal depth.

## Common binary layer; different lifts

Use the Collatz convention T(x)=x/2 (even), (3x+1)/2 (odd). The parity itinerary c of x is uniquely decoded in Z_2 by the [Bernstein–Lagarias conjugacy](https://websites.umich.edu/~lagarias/doc/bernstein.pdf):
\[
\Phi(c)=-\sum_{i\ge0}2^i c_i\,3^{-\sum_{j\le i}c_j}.
\]
For Gilbreath, let q_i be the odd primes and let a_i=(q_{i+1}-q_i)/2. On this normalized gap array, taking an absolute difference has the same mod-2 action as D=I+S with S the forward shift. A Rule 90 impulse (using the usual staggered coordinates) at depth t has polynomial P_t(z)=(1+z)^t in F_2[z]. Thus the *same* stencil acts on the actual a_i mod 2, and its translated rows are legitimate XOR masks on a tape decoded by Phi. A decoded tape is not itself a prime array, and shifting it is not a Collatz descent certificate.

Put u_i=(q_i-1)/2 mod 2. Since a=D u mod 2, at depth 127 on the gap array,
\[
(D^{127}a)_i=(D^{128}u)_i=u_i+u_{i+128}.
\]
All interior prime-ending contributions cancel; this is precisely the parity of (q_{i+128}-q_i)/2. It neither bounds the integer value in that cell nor forces a near-left even strip. Absolute values can erase or reinforce carries invisible here.

## Mixed-gate theorem

Take r≥1 shifted Rule 90 impulses of the *same depth* t≥1 at distinct nonnegative starts a_1<...<a_r=b. Independently toggle each whole mask on an arbitrary baseline tape. Let M be the signed alternating sum of Phi over the resulting 2^r tapes, using the full mixed difference (all-on has plus sign). Then
\[
2^{b+r-1}\mid M,\qquad
{M\over 2^{b+r-1}}\equiv
\prod_{\ell=1}^{r}\binom{t-1}{b-a_\ell}\pmod2 .
\]
In particular v_2(M)=b+r-1 exactly when every b-a_l is a binary submask of t-1. The other case guarantees one more zero digit, not a stated exact valuation.

**Proof.** Write w_j for the toggle of parity bit j relative to its baseline. The i-th summand of Phi, after removing 2^i and its sign, is a product of affine factors in these w_j: the factor at i is c_i 3^{-c_i}, and those at j<i are 3^{-c_j}. Every nonconstant coefficient in an earlier factor has 2-adic order exactly one (the difference is ±2/3); the constants are odd. The coefficient of w_i in the last factor is odd. Thus for a monomial on J⊆[0,i] the coefficient is divisible by 2^{|J|-1} if i∈J, and by 2^{|J|} otherwise. When i∈J the former divisibility is exact.

Each w_j is an XOR of the gates visiting j. As a multilinear integer polynomial in gate controls, a nonempty subset A of those gates has coefficient (-2)^{|A|-1}. The full mixed difference selects the coefficient of the product of all r controls, reducing x_l^2=x_l before extraction. In an expansion from J, the selected A_j must cover all gates. The extra power of 2 is at least r-|J|, with equality only for disjoint choices. No i<b contributes, because the last gate does not exist there; every i>b vanishes modulo 2^{b+r}. At i=b, only terms with b∈J and disjoint choices survive at the leading digit. In fact each assignment of every gate to one visited address ≤b must hit b, since the last gate has no other available address. All such assignments contribute the same odd leading coefficient modulo 2, independently of the baseline. Their parity is the product over gates of the number of visited addresses through b mod 2. A shifted stencil's prefix parity at d has generating function P_t(z)/(1+z)=(1+z)^{t-1}; this gives the result. The infinite sum is valid because i-th contributions tend to zero 2-adically. ∎

This proof also works for arbitrary finite masks with uniquely latest first visit b: replace each binomial by that mask's prefix parity through b. The singleton-bit case reads v_2(M)=b+r-1 for every set of distinct addresses, since every gate has exactly one visit. It follows either from this argument or by taking the difference directly in the Bernstein sum.

## Two depths, two kinds of rigidity

- t=127: the stencil is a solid interval of 128 ones. The first possible mixed digit survives exactly when all shifts back from b are even and at most 126. Three starts 0,2,4 give v_2=6; starts 0,1,4 give v_2=8 on the zero tape, though the three cones overlap.
- t=27: the surviving separations are 0,2,8,10,16,18,24,26. Starts 0,2,10 give v_2=12; 0,4,10 give v_2=15 on the zero tape.
- For actual positive Collatz seeds 27 and 127, the first-to-1 counts are respectively 70 and 31 under T, with 41 and 15 odd steps. The same parity-tape mechanism applies with either itinerary as baseline. Depth 27 or 127 in the theorem is a *stencil depth*, not that seed's stopping time. The classic peaks 9232 and 4372 are in the unhalved convention, not the T convention.
- On the signed integer Pascal board, a mixed sign difference over r physical gates has a factor (-2)^r. Its coefficient is a signed path sum over paths visiting all the marked gates. Extreme source coefficients of **each single board** stay ±1 because each has one path. Integer span, even if saturated, does not change that attainable set. Modulo 3 the factor 2 is a unit, so rank can genuinely improve at third order without contradiction; in the Collatz decoder 3 is a unit in Z_2 but the displayed formula does not give a reduction modulo 3. These are distinct statements and no third-order mod-3 claim is inferred from the theorem.

**Next proof test.** Attach actual-prime legality to a template with prescribed endpoints and prescribed interior just below the first candidate odd height. The dyadic closure identifies the necessary mod-4 port, and the mixed law calibrates the first hidden binary digit under formal toggles. One still needs an estimate for the *physical signed integer carry* on actual consecutive primes, without replacing the admissible single board by the span of many boards.

Three separate archive side trails, not deductions from the transfer: a restricted tournament-vocabulary partition count p_T(27)=127 (parts through 27 are 2,3,5,6,7,10,12,15,21,24; checked by the ordinary coin-change recurrence) in the [partition table](https://github.com/eliottcassidy2000/math/blob/1ba28ba43ce11056cf96f6d62bab5b40a98a0f26/05-knowledge/results/partition_bridge_23.out); the [Fibonacci clock at 127](https://github.com/eliottcassidy2000/math/blob/1ba28ba43ce11056cf96f6d62bab5b40a98a0f26/04-computation/experiments/wall_sun_sun_20261014/golden_fermat_check.out) has Pisano period 256; and a [Chan–Pak family](https://github.com/eliottcassidy2000/math/blob/1ba28ba43ce11056cf96f6d62bab5b40a98a0f26/05-knowledge/results/chanpak_prime_geometry_harmonic_19_37_20261208/README.md) where the odd part of H+1 is at least 127 beyond the k=2 case, instead of 3 or 5 in the inherited two-back-arc lines.

## Same-endpoint legality: an explicit 3-adic veto for the overlapping impulses

This is a different layer from the signed board's mod-3 span. The two input references are [Kaczynski's signed-board saturation](https://github.com/eliottcassidy2000/math/blob/41e3b09cd2e18a6e099e16e5329e9fcd5d33ff88/research/gilbreath_dyadic_coexisting_gate_interactions_erase_integral_defect_20261214.md) (rank 78, 113, 127 in depths of interaction 1, 2, 3) and [Hardy's corrected common-endpoint Collatz cubes](https://github.com/eliottcassidy2000/math/blob/b19a54483f0b16b7f9baee798c8d63b97cd09a89/research/hardy_collatz_27_127_signed_cubes_rule90_overlap_and_endpoint_order_20261214.md). The latter weights a forward contribution by the number of *later* odd steps. Our inverse formula instead has an earlier-odd denominator; both coincide after normalization.

For sign ε∈{−1,1}, a length-N word c and fixed common terminal state y give an inverse
\[
x(c,y)=\epsilon\Phi(c\text{ padded by zeros})+2^N y\,3^{-\sum c_i}.
\]
With r independent XOR controls, the second term has full mixed difference divisible by 2^{N+r}. Indeed its expansion uses one factor of 2 for each changed parity-bit factor, and the XOR expansions supply enough additional powers for every control in the extracted coefficient. Thus the leading prefix-visit formula holds also for a common endpoint, for either sign and arbitrary y∈Z₂, provided every marked tape is supported before N. For singleton masks this recovers Hardy's sharp valuation b+r−1, including the actual (0,2,8) cube. It does not guarantee the inverses are integers at a common positive integer endpoint.

There is a sharp gap between this 2-adic response and integer endpoint legality. On a **zero baseline**, consider two translates a,b of the whole depth-t impulse with m=2^(popcount(t)) ones. Even their two single-toggle words force
\[
  2^N y\equiv\epsilon\, 2^a B_t\equiv\epsilon\, 2^b B_t\pmod{3^m},
\]
where B_t=Σ_i 3^(number of later ones)·2^i is computed in the unshifted stencil; the chronologically last one makes B_t a unit at 3. The exact condition for those two single-toggle words to share an integer endpoint is therefore
\[
 b-a\equiv0\pmod{2\cdot3^{m-1}},
\]
using the order of 2 modulo 3^m (from v_3(4^s−1)=1+v_3(s), by binomial lifting). Sufficiency here is only for the two single-toggle words, not for the full cube: choose an endpoint in the shared residue class and take it large for positivity. The endpoint congruence suffices for a word by running the steps backwards: a final even step is undone by doubling, and a final odd step by (2y−ε)/3, integral by the last congruence, after which one divides out that factor of 3 to pass to the preceding congruence.

Consequently **no two genuinely overlapping translates at either 27 or 127** can be optional whole-mask controls of a common integer endpoint on the zero baseline. At 27 the minimum separation even for just the two marginals is 28,697,814; at 127 it is 2·3^127. This veto applies even to offsets with the strongest 2-adic mixed response. It does not veto the singleton cubes or rule out all nonzero-baseline constructions. The immediate next question is which fixed odd positions on a nonzero baseline can cancel this ternary separation obstruction.
