# No bounded bias for a normalized compact dilation filter

This follows the [split-prime sign criterion](README.md). Fix a compact dilation interval [L,U]⊂(0,∞), and allow a real signed measure μ of finite total variation on it. The prime-side output is
\[
 F_\mu(X)=\int A_K(\lambda X)\,d\mu(\lambda)+\beta Q(X).
\]
Put P(s)=∫λ^(s+1)dμ(λ). To cancel the principal main term, require P(1)=0. In a nonnegative-sign test, a real off-line zero at σ produces a negative Mellin residue exactly if P(σ)>0; to detect a complex zero as well requires a nonvanishing multiplier there. No assumption about complex nonvanishing is needed for the obstruction below.

## The sign needed to catch a real zero forces a positive lobe

Under RH the real Fourier kernel of the normalized zero sum has the large-root-discriminant limit
\[
 k_\mu(t)=\int \lambda^{3/2}h(t+\log\lambda)\,d\mu(\lambda),
 \quad h(v)=\mathbf1_{v\ge0}e^{-v/2}(1-e^{-v}),
\]
because the spectral multiplier is P(1/2+iγ)/[(1/2+iγ)(3/2+iγ)]. For any real σ>1/2 its bilateral Laplace moment is
\[
 \int_{\mathbb R} e^{-(\sigma-1/2)t}\,k_\mu(t)\,dt
  =P(\sigma)/[\sigma(\sigma+1)].
\]
In particular, if P(σ)>0, then k_μ is positive somewhere. Since k_μ vanishes for t<−log U, this gives the quantitative lower bound
\[
 \sup_t k_\mu(t)\ \ge\
   \frac{(\sigma-1/2)U^{-(\sigma-1/2)}P(\sigma)}{\sigma(\sigma+1)}.
\]
The proof is just integrating its supremum against the exponential from −log U to infinity. This lower bound is on the **positive** lobe, not merely the norm. It is in the direction that makes the prime-side inequality fail. Uniform almost-periodic recurrence of the summable zero series passes a lower bound for a fixed finite phase to arbitrarily large X for that field, as in the main note. Thus the requisite square-lattice bias is Ω(log D/[K:Q]) for every fixed sign-correct filter in this class. The argument does not assume linear independence of zero ordinates.

## Adaptive filters do not evade this within bounded support and variation

For a family μ_K supported in the same [L,U], suppose their variations are uniformly bounded and P_K(σ_0)=1 for one fixed σ_0∈(1/2,1). The displayed lower bound is then uniform. For t on a sufficiently large right-hand ray, |k_{μ_K}(t)|≤C e^(−t/2) uniformly, so a point realizing at least half the lower bound lies in a common compact phase interval. The main note's zero-measure convergence is uniform for multipliers λ^(3/2+iγ)e^(itγ)/[(1/2+iγ)(3/2+iγ)] with (λ,t) in this compact set: uniform tails follow from zero counting and the kernel's O((1+|γ|)^(-2)) bound; on a fixed ordinate interval the family is compact in the uniform norm. Bounded total variation lets one integrate the uniform convergence against μ_K. Thus the finite-field zero sum has a uniform positive lobe of order log D/[K:Q] too. The omitted-degree and prime-power terms cost only O(1) on the normalized scale, uniformly in these filters. Recurrence again forces that lobe to matter at arbitrarily late heights.

Therefore merely tuning the dilation weights to the conductor, within fixed dilation scales and bounded variation after normalizing their sensitivity at a real σ_0, cannot yield o(log D/[K:Q]) bias. Possible escapes from this no-go include unbounded dilation range, loss of normalization, growing variation, or an arithmetic certificate that does not require this one-sided sign. Those are separate possibilities, not proofs.
