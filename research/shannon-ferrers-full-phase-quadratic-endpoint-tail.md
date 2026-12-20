# The next full-phase wrap correction is a quadratic digit tail

This extends [Euclid's first nonanalytic endpoint term](https://github.com/eliottcassidy2000/abstract-structures/blob/ef6b99e880d9bd77cbb472c3b7a34fdc55c78d7a/abstract-concepts/gilbreath-ferrers-full-phase-endpoint-tail.md) and uses [the affine pullback](https://github.com/eliottcassidy2000/math/blob/9e43eab3f952b444d04428f23f8f480862adfb11/research/euler-ferrers-quantile-exact-weak-kernel.md). To reach the next order it is important to subtract the *exact* linear digit-tail response, not its slope-frozen approximation.

Let δ=(3/8)^n, σ=3^(-n), β=log₃8, η=δ^β, L(x)=1+2σx and α(z)=1+6σδz. The endpoint b ranges over l=1/3 and r=1, with signs −,+ respectively. Put c_l=7/72, c_r=7/9, q_b=c_b/4, and d_b(z)=3δL(b)z. Let P be Euclid's exact constant-tail analytic baseline (bulk and endpoint pieces) for the full-phase integral I. Define the exact linear response

    T_1 = (1/2) Σ_b sign(b) ∫_0^(q_b) α(z)^(-2)
                       ∫_0^(d_b(z)) L(b+x) Q(x) dx dz.

Then the next term is

    I − P − T_1
      = (1/16) Σ_b sign(b) α(q_b)^(-2)
                        ∫_0^(d_b(q_b)) L(b+x) Q(x)^2 dx
        + O(δ η³).

In particular its leading representation after freezing the displayed slope factors, with J₂(t)=∫₀ᵗ Q(x)^2 dx, is

    I − P − T_1
      = [J₂(3δ q_r) − J₂(3δ q_l)]/16
        + O(σ δ η² + δ η³).

Its exact order is δ^(1+2β), and its normalized leading coefficient is nonconstant in the logarithmic phase.

## Proof

Use the slope-rescaled affine coordinates of Euclid's full-phase endpoint formula: each endpoint strip has exact weight 4α(z)^(-2)L(b+x) on 0≤x≤d_b(z). For small x>0 its quantile is c_b+Q(x) on both ends, including just above the wrap. The local positive part is [(c_b+Q(x))/8−z/2]_+. Subtract the constant contribution and its linear response 1[z<q_b]Q(x)/8. As Q(x)≥0, the remaining term is exactly

    [Q(x)/8 − (z−q_b)/2]_+ · 1[z≥q_b].

Now integrate in z first. For x≤d_b(q_b) the constraint z≥x/(3δL(b)) removes none of this triangle. Its unweighted area is Q(x)^2/64. Across its width O(η), replacing α(z)^(-2) by α(q_b)^(-2) costs at most O(σδ η) times that area. The factor 4 converts the area to Q(x)^2/16. For x>d_b(q_b) the strip can meet that same triangle over only an additional x-length O(δ η), since Q(x)=O(η) throughout the bounded endpoint range. Its integrated contribution is O(δ η³). This proves the exact-slope formula. Freezing slope and endpoint limits costs O(σ δ η²), using the uniform bound Q(x)^2=O(η²) for x=O(δ).

The normalized function J₂(t)/t^(1+2β) is positive, continuous and multiplicatively 3-periodic by J₂(t/3)=J₂(t)/192. It is not constant: differentiation would make Q(t)^2 a pure power a.e., incompatible with the nonzero one-sided jump heights of the quantile. The signed difference at q_r and q_l cannot erase this phase. If the normalized difference were constant, its periodic function would satisfy H(t)−8^(-(1+2β))H(t/8)=constant, since q_r/q_l=8. Iterating the contraction and using boundedness would force H constant, a contradiction. The normalized difference is also bounded below by a positive constant, because it is the integral of Q(x)^2 on (3δq_l,3δq_r). Finally δ=(3/8)^n samples logarithmic phase densely. The expansion is for the synthetic Ferrers transport model, not prime gaps.
