# The λ⁵ interface cap is not the initial Project 11 height charge

Follow-up to the [entropy versus height audit](https://github.com/eliottcassidy2000/absolute-shtuka/blob/7b82f42884f6d2922f06417593275b1c8acd6e32/sources/project11-entropy-local-optimum-versus-height-ledger-20261215.md). [Original M78262](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M78262.lean) exposes a final approximate-fixed-point certificate with B=λ⁵, and its energy-step interface adds λ⁴. That is the correct cost if a consumer sees only those interfaces. It is not the cost of making the same marked packet: the pinned [reading-edition proof of w486195](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/2faf95ef3a515173a4cd78d4f88f3deae7afd15d/Edition/P/Arithmetic/A/ApproximateFixedPointIteration.lean#L178-L255) already starts with **B≤λ²** internally, before weakening it for export.

## Keep the same objects, pay the actual estimate

Write T for the encoding parameter, λ for the scale, ε for firstErrorBound, τ=ελ/T, and J for the prime parameter. The starter is the rational approximation w to the marked partition, scaled by the same lower-scale factor ℓ≤λ used for all local values. The [actual rational approximation lemma](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/2faf95ef3a515173a4cd78d4f88f3deae7afd15d/Edition/P/PrimeCoordinates/E/ExplicitConstantRationalApprox.lean) gives B(w)≤λ and error λ⁻¹; the degree scaling charges B₀=ℓλ≤λ². No marks or comparisons are changed.

In the [energy-step producer](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/2faf95ef3a515173a4cd78d4f88f3deae7afd15d/Edition/P/Arithmetic/B/BoxEnergyStepByFiberAveraging.lean#L323-L380), take K=ceil(λ), R_j the carried radius, r_j=floor(R_j+2), and H_j the recorded support height of the chosen marked fiber. Dividing the evaluation-degree bound by K gives the charge
```
L_j = C K r_j² log(2 H_j K r_j).
```
This is literally the quantity accepted by centered_fiber_rat_and_first_moment (lines 95–125). It leaves the *same output*, all stabilizer data and both local comparisons intact. Replace L_j=λ⁴ by this smaller bound before the final weakening. For a uniform number under the current source assumptions take K≤2λ, r_j≤3λT² and log(2 H_j K r_j)≤11 log J, as in that proof:
```
L_j ≤ D := 198 C λ³ T⁴ log J ≤ ε³ λ⁴.
```
The last inequality uses 198 C≤T, log J≤T and the iteration's T⁶≤ε³λ. More tightly, when the individual samples are known, replace the term K·B in the evaluation estimate by Σ d.D(E.z_a) (the actual sum used by the producer) and carry the resulting averaged cost. These are certified upper bounds, not exact lower bounds on the minimum height.

## Stop against the same energy threshold

The proof calls the energy step at indices j with j≤M=floor(T⁴/(50ε²)); it needs one final call to certify that no advance is needed. Keep the old stopping rule, but carry B_j≤B₀+j D. Thus the compressed scalar input condition for **this budget check** is J≥B₀+M D, with no extra D for the unused final output. The exported packet itself can keep the same sharper cap, since the stopping branch returns the input packet. Consequently the uniform upper bound is
```
B_export ≤ λ² + ε T⁴ λ⁴/50 ≤ λ² + ε⁴ λ⁵/(50 T²).
```
For a named packet an even tighter stopping count follows from A=||u₀||² and the strict decrease Δ=τ²−23λT²>0 on each successful call. At most max(0,ceil(A/Δ)−1) successes are possible: after j positive steps the energy is strictly smaller than A−jΔ. One may take A≤ℓ²(√H(Z)+λ⁻¹)² from the *same* starting partition Z. This does not change which samples are allowed and leaves the other per-index numerical checks valid because it never enlarges the original bound M.

## Which numerical checks still depend on J?

The producer invokes much stronger global scale hypotheses (in particular λ⁵³⁰≤J at line 270). Its two elementary uses of the derived λ²⁰≤J are separately replaceable in the numerical estimates: at J≥λ² and T⁶≤λ, the estimates K≤2λ, r_j≤3λT², H_j≤9J¹⁰ imply 2 H_j K r_j≤J¹², and J⁹≥λ¹⁸≥22 T λ⁷ supplies the same distinct-node exception budget, provided the original prime-count lower bound is independently available. Thus the explicit degree charge under these replacement numerical bounds is 216 C λ³ T⁴ log J. This does not replace the separate global reduction, prime-count, approximation, or scale arguments passed into this theorem. In particular the toy evaluation of the entropy inequality at λ=225 is *not* an admissible instance of this iteration with T≥10⁶. No global J reduction or absolute shtuka follows by changing the bound here alone.
