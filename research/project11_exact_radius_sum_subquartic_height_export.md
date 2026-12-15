# The genuine Project 11 iteration ledger is subquartic

This tightens the [actual-height export audit](https://github.com/eliottcassidy2000/math/blob/c8c999dec1956f5e75350f0f2df0f9284cadc538/research/project11_actual_height_ledger_compression_before_export_20261215.md), using the source's stronger scale exponent instead of converting the local charge to ε³λ⁴. The marked objects, thresholds and comparison hypotheses stay unchanged. **The same packet can be exported with height below λ⁴, not merely below λ⁵.**

## Keep the real radius and add the paid calls

The [actual iteration state](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/2faf95ef3a515173a4cd78d4f88f3deae7afd15d/Edition/P/Arithmetic/A/ApproximateFixedPointIteration.lean#L60-L78) carries R_j=λT²+4j, where j is the number of previous successful advances. At the [energy producer](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/2faf95ef3a515173a4cd78d4f88f3deae7afd15d/Edition/P/Arithmetic/B/BoxEnergyStepByFiberAveraging.lean#L260-L354), k=ceil λ, r_j=floor(R_j+2)=r_0+4j, and H_j≤9J¹⁰. The local charge is C k r_j² log(2H_j k r_j), and the initial charge B_0 is at most λ². After m actual advances the exact quadratic radius sum is
```
Σ_{j<m} r_j² = m r_0² + 4 r_0 m(m−1) + (8/3)m(m−1)(2m−1).
```
Pay the final successful advance only when it happens; the stop check reads the already available packet. The polynomial sum multiplies any common upper bound on C k log(2H_j k r_j), or use the per-call logs directly on a named trace.

## Subquartic certificate from already supplied inequalities

Throughout the source let T≥10⁶, T⁶≤ε³λ, ε≤1, 198 C≤T, log J≤T, T⁵⁷≤λ, λ⁵³⁰≤J and m≤T⁴/(50ε²). The last two strong scale inequalities are used, not eliminated. For every actual paid call,
```
k/λ ≤ 1+1/λ,
r_j/(λT²) ≤ 1+(2/25) ε/T⁴+2/(λT²).
```
The second follows by substituting the index bound into 4j/(λT²) and then using T⁶≤ε³λ. Even the weak consequence λ≥10³⁶ makes each ratio <1+10⁻²⁰. Therefore 2H_j k r_j≤19 J¹⁰ λ^(7/3) by T⁶≤λ. Since log 19<3, log λ≥72, and log J≥530 log λ,
```
log(2H_j k r_j) / log J
 ≤ 10 + (7/3+1/24)/530 < 10.0045.
```
Including the very small rounding factors gives a local charge at most 10.005 C λ³T⁴ log J, instead of the coarser factor 198 with the same power envelope.

For the main gain, keep that power envelope when multiplying by the step count:
```
B_export ≤ λ² + (10.005/50) C λ³ T⁸ log J / ε²
         ≤ λ² + (10.005/9900) λ^(11/3) T⁶
         ≤ λ² + (10.005/9900) λ^(215/57)
         < λ⁴.
```
The middle inequality uses ε⁻²≤λ^(2/3)/T⁴, C≤T/198 and log J≤T. The last uses T⁵⁷≤λ, giving 11/3+6/57=215/57<4. Because the proof is monotone in the input budget, one can still weaken to the old public interface when needed; a consumer that retains the sharper mark can use λ⁴ for the exported packet.

Archive moves: the [separate local entropy gate](https://github.com/eliottcassidy2000/absolute-shtuka/blob/7b82f42884f6d2922f06417593275b1c8acd6e32/sources/project11-entropy-local-optimum-versus-height-ledger-20261215.md) supplied the scale/height distinction; the [finite extraction ledger](https://github.com/eliottcassidy2000/math/blob/bda57b35be417444885568f6cc2e5a059bbc18be/01-canon/theorems/THM-3002-epoch-closure-normal-form-and-bernstein-capacity-criterion.md) motivates counting only completed updates; the [marked Ferrers fiber audit](https://github.com/eliottcassidy2000/absolute-shtuka/blob/3f12f5cb0576a26f2d3e7b8299341a865900bcef/notes/project11-ferrers-frobenius-fibres-20261215.md) distinguishes keeping a comparison from changing its written bound. This is a source-level inequality audit, not a Lean build or a relaxation of the global scale selection. It does not choose a common integral pivot.
