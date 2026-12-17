# Artin prime-correlation source: each normalized bin gains a sharp low-frequency factor

## Original dependency and scope

The [#1152 reading-edition guide](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/585c4dba9ecc063f8e043ffb51957785c6be822c/Guides/ArtinHolomorphy.md) traces the deterministic-shift reduction and bin construction in Project Zeros. The coded original [M77031 lines 17–38](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M77031.lean#L17-L38), theorem `w156273`, already assumes exact bin mass matching in `hc`. In [lines 219–277](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M77031.lean#L219-L277) it uses mass matching for the L¹ calculation, then takes a triangle-inequality Fourier bound and an independent bounded-variation estimate. [M32764 lines 204–240](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M32764.lean#L204-L240) separately handles the step target and invokes the correlation estimate for the same approximant. No modification of the approximant, arithmetic inputs, or Lean kernel claim is made here.

## Exact contribution of bin mass equality

For a real signed integrable error E supported on an interval of length Δ, with integral zero, define the transform using the character exp(iωu), where ω is angular frequency. Then

    |Ê(ω)| ≤ ‖E‖₁ sin(min(|ω|Δ/2, π/2)).

Indeed the positive and negative parts have equal mass m=‖E‖₁/2. For m>0 write their normalized measures as μ₊ and μ₋. Then Ê/m is the average of exp(iωu)−exp(iωv) with respect to μ₊×μ₋. The maximum distance between two points of that arc is exactly 2 sin(min(|ω|Δ/2,π/2)). The factor is the best possible under just these hypotheses: put narrow positive and negative bumps around two positions with maximal separation and let their widths tend to zero. If one endpoint is open, take a limit from the interior. The estimate applies with the source's choice of sign as well, and with the corresponding conversion if a Fourier convention uses 2π.

Let F denote the block approximant, S the target's bin average, and L the source `logScaleBound`. Every bin contains the same F and S mass; no separate normalizing factor or variational claim is needed. Summing the sharp interval estimate and retaining the existing high-frequency bound gives

    |(F−S)^̂(ω)| ≤ (L/Δ) min(128 β sin(min(|ω|Δ/2,π/2)), 208/|ω|).

The second term is interpreted as +∞ at zero (using the original angular variable). In particular the first term is ≤64 β L |ω| for small |ω|Δ, and F−S has exactly zero Fourier read at zero frequency. The insight is to preserve each bin's signed cancellation up to the Fourier step; taking the global L¹ norm too early loses it.

## The last uncovered piece is not another balanced bin

Write G for the source target and G_tail for its restriction beyond the last retained full bin. The error F−G+G_tail has zero mass on every full bin. For its step-average component the source's full-bin estimate, summed over bins, is at most (2+|γ|)Δ(Δ+L). Thus

    |(F−G)^̂(ω)+Ĝ_tail(ω)|
      ≤ [128βL/Δ + (2+|γ|)Δ(Δ+L)] sin(min(|ω|Δ/2,π/2)).

In particular at ω=0 the sole difference is precisely the negative omitted tail mass (bounded in the source by 4Δ). Applying a cancellation factor to this tail would be an invalid extra saving. The original high-frequency comparison is unchanged. A separate condition balancing each first moment would improve the interior cancellation to quadratic order, but the source only supplies equal zeroth moments; the near-endpoint examples show why it cannot be inferred.

This sharpens an analytic sub-bound used in the assembly. It does not replace the layered prime correlation hypothesis, furnish Artin holomorphy independently, or identify an absolute shtuka.
