# A finite étale root cover that cannot carry the Frobenius lift

## From the old Kummer test to an obstruction at an unexpected prime

The [integral Kummer overlap](../absolute_shtuka_kummer_torsor_overlap_20261209.md) kept the torsor before taking traces: at a good place the framed extension was genuine common data, not two independently chosen coefficients. Here is an even smaller cover testing whether one can insist on *functorial lift endomorphisms* rather than geometric Frobenius comparisons.

Let B=B_5 of the main note and v=3−X²=(−1,phi²). This is a global unit in B. Over B[1/2],
\[
 C=B[1/2][t]/(t^2-v)
\]
is a finite étale double cover: 2t is a unit. Its generic normalized components are Q(i) from the rational branch and K×K from the golden branch. Yet **C has no lift of absolute Frobenius at 5**, even if one does not require it to extend the prescribed lift on B. Start from either K factor. Its possible source factors are K (Q(i) cannot embed in K), and the finite ancestry lemma forces an eventual Q factor, absent here. This is not Kummer ramification at 2: we already removed 2 and the cover is étale over B at 5.

There is a direct check of the failure on the relative cover. Psi_5 sends v to −1. Pullback changes the K reading of the cover from two marked split points t=±phi to a nonsplit quadratic cover t²=−1; K is real. On the common F5 residue, both covers look split, with roots ±2. Thus the local residual card and all its point counts cannot detect this particular generic incompatibility. Away from 2 and 5 the components are finite étale over the ordinary base, and their usual unramified Frobenius lifts exist. The mismatch is specifically at the conductor where the base lift moves to a different branch.

A usable correction in this example is a **comparison correspondence**, keeping both covers in
\[
 C\otimes_{B[1/2]}\Psi_5^*C .
\]
It is finite étale over the same base, and on the K sector is K(i)×K(i). On each marked split sheet a comparison must have degree at least two to acquire a root of −1; the tensor comparison attains that bound without identifying the two sheets. Full étale functoriality cannot mean every cover receives a strict lift on the same finite carrier. This construction does not yet provide composition and duality on the whole absolute site.

A second control is the real conductor-7 unit v_7=(1,x³), with cubic-root cover t³=v_7 after inverting 3. A K_7 component with t=x can only flow to itself or a rational source: the other factors include nonreal Q(zeta_3) or K_7(zeta_3) and cannot embed there. The only rational branch has t=1. Its residue 1 is incompatible with t=x≡2 mod7 on the marked sheet. Thus this finite étale cover also fails to inherit a lift at 7. This gives a ternary counterpart of the double cover, not an extrapolation from one computation.

## Keep the operator and the non-split integral eigenframe

The Fibonacci matrix M is an integral automorphism of rank two, although its scalar golden eigenvalue cannot be a global unit of a finite reduced strict Frobenius ring. It can be kept as an ordinary linear transport on B^2, commuting with coefficientwise Psi_p at every p; equivalently the free module has its evident linearized Psi_p-base-change isomorphism and a separate commuting step operator. This distinction is essential: M is not declared to be geometric Frobenius, and its archimedean spectrum is not a claim of Weil purity.

The ordered eigenvectors (phi,1) and (phi',1) over O_K span a sublattice with cokernel exactly O_K/(sqrt(5))=F5. The matrix with those columns has determinant sqrt(5) and has a unit entry. Equivalently the eigenvalue algebra over O_K lies in O_K×O_K as the pairs that agree modulo sqrt(5); the two eigenvalue projectors have a denominator at that prime. Off the ramified prime diagonal reading is harmless; at 5 the common residue is a visible Jordan extension. In fact M mod5 has eigenvalue 3 and a nonzero square-zero part N; M² mod5 still has nonzero square-zero part 6N=N. The existence of an independent scalar lift for phi² does not license splitting the integral operator.

For the [physical 19→23 affine excess](../chan_pak_second_gap_interaction_lift_20261209/RECURSION_AND_ARITHMETIC.md) the compactly-supported Tate contribution is genuinely from the affine r+s-space. One may tensor its realization with the marked rank-two transport and read p^(r+s)·tr(M^k) with two independent parameters p,k. The Tate weight and the step/lap are not the same generator. The common carrier and conductor discrepancy can be tested over Spec Z; this does not construct the sought shtuka, global trace formula, or positivity.

## Why these old examples actually helped

* [998001](../decimal_998001_radix9_gray_tournament_clock_20261209.md): a missing visible digit was a carry, not a missing state. Here the local F5 fiber is present; the hidden datum is which generic branch transported into it. Just adding another visible phase cannot repair the incompatibility.
* [Snaky and Collatz](../snaky_collatz_elliptic_transport_filters_20261209/README.md): equal position and slope can conceal distinct integral intercepts. In the present example the residual equality likewise coexists with distinct *generic* quadratic covers. This is an exact categorical control on when a marked return should count as the same return, not a transfer of Collatz dynamics.
* [Rule 30](../rule30_six_bit_context_optimal_probe_compression_20261209/README.md): a probe that reads marginals cannot recover an interaction. Our replacement probe is the comparison tensor over one marked common base, whose generic degree detects what point counts at the common residue miss.
* [Golden Euler and Zeckendorf](../curried_golden_euler_and_zeckendorf_20261209/README.md): normalizing an ideal product uses odd golden-unit corrections. The scalar theorem is an obstruction to implementing all those signed corrections as independent global units; the original rank-two shift remains integral and composes unconditionally.
* [The Leech/Monster glue](../monster_baby_zsigmondy_leech_13_seam_20261209.md): repeat counts and lifted actions are different tests. Here the analogue of the discriminant glue is an actual conductor cokernel, with pulse zero at the ramified Frobenius transport and identity away from it.
