# Switch locations and jump sizes recover the analytic lane

No weighted tail is necessary if both the exact locations and the unweighted sizes of the sufficiently late count-switch jumps are kept. They determine the analytic loss germ g(z)=Mz−Δ(z) at its positive tangent point s. As usual the affine tangent part of Δ is invisible. This is exact model identifiability, not a reconstruction from noisy data or prime residues.

By [the switch-involution classification](https://github.com/eliottcassidy2000/math/blob/34b68ecb7b92229dd71e9b123127a2839b019f14/research/hadamard-gilbreath-switch-involution-one-ledger-reconstruction.md), locations D_k determine the involution σ exchanging the two equal-cost deficits a_k=D_k/k and b_k=D_k/(k+1). Put w(z)=(z−σ(z))/2 and g(z)=z F(w(z)^2), with F(0)=0 and F′(0)>0. Then each observed unweighted jump J_k in the derivative of the maximum gain gives directly

    F′(q_k) = J_k / [2 w(a_k)(a_k w′(a_k)+b_k w′(b_k))],
    q_k=w(a_k)^2.

Indeed the maximizing active count goes from k to k+1 as U crosses D_k, so J_k=g′(a_k)−g′(b_k). Differentiating g, the two undifferentiated F terms cancel, and w(b_k)=−w(a_k). The denominator is positive for all sufficiently late k because w′(s)=1, a_k,b_k→s>0, and w(a_k)>0. In fact it is asymptotic to 2s²/k. The q_k>0 tend to zero (asymptotically s²/(4k²)). Infinitely many exact jumps therefore determine F′ by the analytic identity principle, and F(0)=0 supplies the integration constant.

## A finite bank cannot do the same

Even if the involution is given exactly, any finite list of switch jumps leaves infinitely many inequivalent loss germs. Add to F a small multiple of

    q ∏_(i in the measured bank) (q−q_i)^2.

It vanishes at zero and its derivative vanishes at every measured q_i. Taking the multiple sufficiently small retains F′(0)>0 and the same involution, hence the same late switch positions; on a fixed small neighborhood of the finitely many specified deficits it also preserves the strict two-branch crossing inequalities. It changes the analytic germ while keeping all measured jumps. The countable exact data resolve this ambiguity; a finite experiment needs an a priori restriction on the lane family.

The difference from [one weighted ledger plus switch locations](https://github.com/eliottcassidy2000/math/blob/34b68ecb7b92229dd71e9b123127a2839b019f14/research/hadamard-gilbreath-switch-involution-one-ledger-reconstruction.md) is that the two local one-sided slopes supply F′ directly at named invariant values, rather than extracting coefficients from integrated cells.
