# The growing-modulus crossover for the signed shell read

The [exact sign readout](https://github.com/eliottcassidy2000/math/blob/175ee1c4f7978cbf1febfd1f60a582caadf79f05/research/gilbreath-primorial-shell-exact-sign-readout.md) isolates the unmatched cheap population at aligned exponent E=1, where E=v_3(h)−v_3(c) and c is the cheap drift multiplier. Reading E mod m mixes this leftover with matched phases at E=1+m,1+2m,… . The loss therefore has a crossover at m of order log drift, even though no bulk exponent register is uniform there.

Fix k≥3 supported primes, set T=log X and a=log 3. Use a shell of logarithmic width 0<ℓ≤1 with ℓ T^η→∞, where η>0 is any common valid effective saving for the full support and the support with 3 removed; take η<1/2. Let ε_T be the total variation of the full drift laws of the two signs, and V_m that of their aligned exponent residues mod m. Then exactly
```
(ε_T−V_m)/ε_T = Pr_expensive(E≡1 mod m).
```
Indeed the face is a point mass at residue 1, while the cheap law is a mixture of that face and the matched expensive distribution. This uses aligned exponents from the *same physical drift*, not the denominator exponent of each sign before pairing.

## Uniform sum and critical regime

The exact residue probability is, uniformly for positive integers m,
```
Pr_expensive(E≡1 mod m)
 = [(k−1)a/T] Σ_(j≥1) (1−a j m/T)_+^(k−2)
   + O((1/m+1/T)/(ℓ T^η)).
```
Here is the direct proof. The relevant aligned exponents are E=1+jm, j≥1. Slice at each such exponent, leaving radius R_j=T−log c−a(1+jm) on the other k−1 primes. The [shrinking shell count](https://github.com/eliottcassidy2000/math/blob/f7d5fc8270dac0fdcb06f36ed384748ea5c9f734/research/gilbreath-shrinking-primorial-shell-power-saving.md) applies on each slice with absolute error O(1+R_j^(k−2−η)) at R_j≥0. Negative radii have no points. Replacing R_j by (T−ajm)_+ in the main term costs O(ℓ T^(k−3)) per slice. There are O(T/m+1) slices, including any near the boundary, so division by the expensive bulk count gives the stated error. The denominator relative error is O(1/(ℓT^η)) and the main probability is O(1/m).

If m=o(T), the displayed sum is a Riemann sum and yields
```
(ε_T−V_m)/ε_T = (1/m)[1+O(m/T+1/(ℓ T^η))].
```
This is a relative law on the *discarded fraction of the sign signal*, not a total-variation approximation between two distributions of the entire exponent vector. Only the pair of primes surviving on the face is needed to count the false positives.

If am/T→γ∈(0,∞), then instead
```
T(ε_T−V_m)/ε_T → (k−1)a Σ_(j≥1) (1−jγ)_+^(k−2).
```
At γ≥1 the limit is zero; if m exceeds the largest possible aligned exponent minus one, the lost fraction is exactly zero. For k=3 and γ between 1/2 and 1 only j=1 contributes, so the scaled loss is exactly the linear ramp 2a(1−γ). The positive-part formula stays continuous when an alias reaches the outer boundary. Since ε_T itself is of order 1/T, this crossover is a second-order effect in the absolute sign difference.

The comparison is with the [growing marked register](https://github.com/eliottcassidy2000/math/blob/42a3d8a58b8fa43750cea98cef1b2ace17a7a024/research/gilbreath-shrinking-shell-growing-exponent-registers.md): at this scale the bulk register cannot be treated as uniform, but the one residue that aliases the face is still countable by its actual slices. All phases here belong to a fixed-support wheel model, not a distribution of consecutive primes.
