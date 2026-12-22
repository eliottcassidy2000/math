# Selfpaired wild midpoint count in rank two

This fills the rank-two **residue midpoint** gap left by [Erdős's paired integral census](https://github.com/eliottcassidy2000/math/blob/e236c318bad718b42b8362ad2c8bf128069af665/research/erdos-project03-wild-relative-all-rank-reciprocal-integral-census-and-metabolic-middle-layer.md). Odd tame order in the trace model gives one symmetric selfpaired linear factor and may give nontrivial Hermitian selfpaired factors. This note counts each split rank-two selfpaired primary separately and does not yet impose integral boundary or base-trace weights.

Let P=2h+1, R=K[t]/t^P, and use involution (a t^j)*=bar(a)(−t)^j. In the symmetric-linear case bar is trivial, |K|=q. In the Hermitian case bar is the nontrivial involution and |K|=s². For a nondegenerate rank-two form with split reduction, the counts of self-dual R-submodules are respectively

    2 Σ_(d=0)^h q^d        and        (s+1) Σ_(d=0)^h s^(2d).

The free terms are the d=h summands; all other terms are genuine nonfree midpoints. At length P=3, symmetric p=3 yields 8 midpoints (6 free), Hermitian |K|=9 gives 40 (36 free). At P=1 these are the ordinary two symmetric lines and s+1 Hermitian lines.

## Local model and count

The parameter can be taken from the Cayley transform t=(U−1)/(U+1) of the wild operator U because p is odd; the adjoint inverts U, hence t*=−t. The tame primary coefficient field gives the involution bar. In the Frobenius trace model one can work with an R-valued Hermitian pairing: use the Frobenius functional ℓ on R extracting the top coefficient and applying Tr_(K/Fp). The top degree P−1 is even, so ℓ(r*)=ℓ(r), and ℓ(rs) is perfect. The trace pairing B defines H by ℓ(rH(x,y))=B(rx,y) for all r. Balanced adjointness gives sesquilinearity and symmetry with respect to *, while nondegeneracy identifies the adjoint modules. For an R-submodule, the trace annihilator equals the H-annihilator because the test can be multiplied by every r.

In the split case lift a primitive isotropic residue vector e and a partner y with H(e,y)=1. If H(e,e)=c∈(t^j) is self-adjoint, e−cy/2 has norm in (t^(2j)); recalibrate the partner after each correction. Iterating lifts an isotropic primitive vector. Normalize a partner f, then subtract H(f,f)e/2 to make it isotropic as well. Thus the form admits a hyperbolic basis. Nonsplit reduction has no midpoint by the middle-layer obstruction (or by the reduction at length P−2u below).

A self-dual U with Smith exponents u≤v must have u+v=P (the opposite exponents are P−v,P−u). Consequently U contains t^(P−u)R² and is contained in t^uR². Divide by t^u and reduce modulo t^(P−2u). In that quotient, U is a primitive free line, and isotropy is exactly norm zero for the reduced hyperbolic form: the divided norm scales by (−1)^u t^(2u). Conversely each such line gives precisely one U by inverse image. This partitions the census by u=0,…,h.

Write D=P−2u. In a chart lifting any fixed isotropic residue line, the slope of a nearby line is corrected by an element of tR_D satisfying x+x*=0. One can put the chosen residue line on the e-axis by the lifted hyperbolic basis construction. For the symmetric case only odd powers of t contribute, giving q^((D−1)/2) lifts per residue line. For the Hermitian case each coefficient of positive degree belongs to one dimension over F_s (trace-zero in even degree, fixed in odd degree), giving s^(D−1) lifts per residue line. Summing proves the formulas.

## Archive routes
- [Inverse-trace hyperbolic packet](https://github.com/eliottcassidy2000/math/blob/aefe90fffda1aa6f3b117bd5b30e9eeb93e865d7/05-knowledge/results/inverse_trace_lattice_20261020/TRACE_HYPERBOLIC_PACKET.md) retains a perfect pairing behind vanishing scalar traces.
- [Hodge residual unique dyadic descending line](https://github.com/eliottcassidy2000/math/blob/aefe90fffda1aa6f3b117bd5b30e9eeb93e865d7/research/hodge-residual-unique-dyadic-descending-line.md) distinguishes isotropic lines in a quotient from lifts in the actual form (at a different prime).
- [Heron rulings through a marked flag](https://github.com/eliottcassidy2000/math/blob/aefe90fffda1aa6f3b117bd5b30e9eeb93e865d7/research/scalar_quadric_heron_prime_power_line_lifts_20261215.md) keeps primitive free lines separate from divided ones, the distinction used by the Smith sum here.
