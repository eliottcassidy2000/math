# The trivial-twist ERH cap: exact last-step error budget and its local boundary

Source audit against the [MIT verification index](https://math.mit.edu/~drew/alpoge-anon-claude/index.html), [reading guide #1054](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/commit/40d6ee3bb0593bcddd261a131508c45db30252b0), and the pinned original project. The independent calculation below sharpens a scalar absorption step, not the proof's geometric, residue, band-approximant, or nontrivial-twist hypotheses. No new Lean rebuild is asserted.

## Original dependency and the two norm charges

- [P.M44766:23–65](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M44766.lean#L23-L65), `w269596`, merges the stabilizer and norm thresholds, then uses T≥100, β≥T^10, inner scale T₂=T^30 and the norm bound ||y||≤T³.
- [P.M44766:68–104](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M44766.lean#L68-L104) rescales the weights by their maximum M≤βT (including the zero-weight case), applies the mixed pairing bound and the stabilizer residue estimate, and invokes `w052788` with σ=1 to read the residue cardinality P.
- [P.M44766:105–153](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M44766.lean#L105-L153) relaxes the inner error T√δ+δ (δ=T₂^−10) to 2/T³. The mixed stage contributes a norm error 2T³. The final cover estimate `w237077` and its norm comparison `w829029` contribute another 2T³; the combined scalar payment is 4T³, not 2T³. [Lines 155–168](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M44766.lean#L155-L168) cover these by β/T, then retain the other nonnegative main-bound terms.
- [P.M25603:47–90](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M25603.lean#L47-L90), `w097167`, calls the identity-twist lemma in its σ=1 branch and switches to different layer, separation, and prime-component inputs otherwise. In particular the other branch retains the threshold c≥39; it is not improved by the following absorption.

## Exact scalar threshold

Keep the same upper estimates without replacing the small powers. With T₂=T^a the total final error majorant is
```
4T^3 + M (T^(1-5a) + T^(-10a)),     0 ≤ M ≤ βT.
```
Uniformly over that permitted interval for M, this majorant fits β/T **if and only if**
```
T^(3-5a) + T^(2-10a) + 4T^4/β ≤ 1.
```
The uniform necessity is only for these scalar majorants: it comes from evaluating at M=βT, not from asserting that a geometric example attains both errors. In particular β≤4T⁴ leaves no positive finite inner error allowance, and a≤3/5 cannot be absorbed by these estimates at any β.

For an exact threshold at fixed T>1 and β>4T⁴, set A=1−4T⁴/β and r=T^(3−5a). Then the condition is r+r²/T⁴≤A. The largest allowed r is
```
r_* = 2A / (1 + sqrt(1 + 4A/T^4)).
```
Thus a_min=3/5−log(r_*)/(5 log T). At the original inner exponent a=30 the threshold for β is exactly 4T⁴/(1−T^−147−T^−298). For comparison, the scalar step also closes at the much smaller integer inner exponent a=1 and β=5T⁴ for T≥100; the two small terms are then T^−2+T^−8. This does not change the upstream value of T₂ or produce the upstream norm/residue majorants at a=1.

An asymptotic boundary makes the two budgets visible: with β=C T⁴ for C>4 and a=3/5+λ/log T, the criterion is
```
exp(-5λ) + T^(-4) exp(-10λ) ≤ 1 - 4/C.
```
The equality at the limiting first term is not a finite-T certificate. Any strictly larger fixed λ works for sufficiently large T at this scalar step.

## Why the residue cardinality cannot identify the twist

The proof uses σ=1 to conclude that the P-power map fixes the entire residue image, which bounds its cardinality by P via X^P−X and hence gives equality, since the image contains the prime field. The reverse does not identify σ as a global automorphism. For example, take Q(√5) and the ramified prime over 5. The residue field is F₅. If t=(1+√5)/2, then modulo this prime t=3, and conjugation t↦1−t still gives 3. Thus the nonidentity conjugation acts trivially on that residue field. This is precisely why reading the local cardinality is weaker than carrying the original identity-twist hypothesis.

The improvement is a verified numerical interface for a reconstruction: two charges must be retained, and an exact scalar budget can be tightened once they are named. It does not remove the independent requirements on the stage, or establish absolute-shtuka gluing.
