# 000102 — Krein completion of the quarter barrier, with an exact parity gap

Cycle 169/223. This is an analytic number theory session; only the title of the source directory prompted comparing two classes of functions.

The previous cycle bounded the autocorrelation-derivative family. We can now remove its unimodality and autocorrelation assumptions. The literature already gives the weighted Paley–Wiener extremal formulation: see Carneiro et al., [Sharp embeddings between weighted Paley–Wiener spaces](https://arxiv.org/pdf/2304.06442), Lemma 13 and §6. Our contribution here is the explicit projected logarithmic parity calculation and the numerical ceiling from the preceding proof, as applied to the Andrica one-sided explicit formula.

## Full monotone class
Let w be an even nonnegative normalized integrable weight supported on [−1,1], with entire Fourier transform K. Assume K is nonincreasing for u≥0, and V=∫₀∞ u(−K'(u))du finite. This entails K≥0 by its vanishing at infinity. The ideal constant in the one-sided zero sum method is 1/V.

H(z)=−K'(z)/z is entire (removable origin), even, nonnegative on the real axis, exponential type at most 1, and ∫ (1+u²)H(u)du finite. Krein's decomposition (Lemma 13 with ν=−1/2, δ=1/2) produces H=G G*, G entire type ≤1/2 and square integrable on R. Ordinary Paley–Wiener means G is the Fourier transform of an L² function supported on [−1/2,1/2]. Translate its support to [0,1], which does not change |G|. The second moment of H forces this function f in H¹(R), hence H¹₀(0,1), possibly complex and not symmetric. Write A=∫|f'|², D=∫₀∞ u|G|²du. Normalization gives D=1; V=π A by Plancherel. Without normalization the relevant value is π A/D. The logarithmic quadratic form from cycle 101 applies also to complex derivatives by conjugate polarization.

## The exact missing parity calculation
On L²(0,1), let B have kernel −log|s−t|, and P project away constants. For g=f', ∫g=0. Since |G|² is even, D=<g,Bg>. Reflection Rg(s)=g(1−s) commutes with PBP. The odd sector has the operator L/2 of cycle 101 (L(x,y)=log((x+y)/|x−y|)); its squared HS norm is π²/12 and its leading eigenvalue lies between .7828945 and .784602.

What about the mean-zero even sector? The entire B has HS²=7/2. Its row integral is m(x)=1−x log x−(1−x)log(1−x), mean 3/2. Direct beta-integral derivatives give
∫m² =17/6−π²/18.
For example ∫x²log²x=2/27 and ∫x(1−x)log x log(1−x)=37/108−π²/36; the entropy cross term is essential.
Consequently
||PBP||_HS²=||B||_HS²−2||B1||²+|<1,B1>|²=1/12+π²/9.
Subtract the odd sector exactly:
||PBP restricted to even mean-zero||_HS²=1/12+π²/36.
Its norm is at most sqrt(1/12+π²/36)<.598, strictly below the odd sector's lower bound .7828945. This is a quantitative exclusion of the entire opposite-parity sector, without a symmetric-factor assumption.

Splitting any complex g into its two parity components splits both A and D; its quotient D/A cannot exceed the maximum sector quotient. The maximal odd eigenfunction becomes nonnegative on its reflected half through the positive L kernel, so integrating it gives a real symmetric unimodal f. Its autocorrelation window is nonnegative, supported and normalized, and realizes the optimum. Hence the optimum over all the specified monotone compactly supported windows equals the previous autocorrelation optimum.

## Consequence
The ideal coefficient lies strictly between .24920306 and .249747, as certified in cycle 101. Thus *no even, nonnegative, normalized compactly supported window whose Fourier transform decreases on the positive axis can make the elementary one-sided weighted-variation argument reach 1/4*. This says nothing against using anisotropic phase, dependent zero constraints, nonmonotone windows, higher moments or an arithmetic proof of the actual signed bound. It also does not prove Andrica. The significance is that the seemingly restrictive cubic mixture route was already nearly globally optimal for that mechanism.

## Archive connections
* [Metagraph's own even/odd lines](../07-reflections/the-metagraph-lines-are-the-even-odd-split.md): symmetry sectors must be tested separately, rather than identifying the reflection-fixed set with the complement quotient.
* [Gilbreath smooth staircase reflected logarithmic energy](./gilbreath-staircase-smooth-field-reflected-log-energy.md): the reflected energy becomes the dominant sector, while centering removes the constant direction.
* [Artin Pick fixed harmonic mass Paley–Wiener limit](../05-knowledge/results/artin_pick_fixed_harmonic_mass_paley_wiener_limit_20261210.md): a finite time support turns a spectral feasibility problem into an operator calculation.
* Weil's three gap-arm charge isolates independent contributions; here odd/even is an orthogonal resource decomposition and the discarded sector has an explicit norm cap.
