# Above four directions, a Latin register no longer captures every lift

The [four-direction Latin correspondence](https://github.com/eliottcassidy2000/math/blob/c3c87b08dc05726617038f3ceeea032cbb1e24a5/research/riemann-witt-four-direction-flat-latin-hypercube-correspondence.md) admits an exact Walsh explanation and a limit. For an affine menu S of size 2^r on a fixed linear Hamming shore:
- Any Latin hypercube of order |S| on the inner syndromes in each parity block yields one saturated partner.
- For r≤2 these are all partners.
- For every r≥3 there are partners whose direction changes **with all inner syndromes and parities held fixed**. The missing data can be named as a non-affine Walsh mode on a coordinate coset. It is not another Latin table on the same arguments.

## Inner-mode equations

Translate the labels so 0 belongs to S and S is linear. In the all-even parity block, choose linear sections of the inner syndrome on each coordinate coset of S. The parent variables are then the inner syndromes (with sum zero) and a vector in the product of the inner Hamming kernels. Fourier transform only in the latter variables. A character is represented by functions λ_j:S→F₂ on each coordinate coset j, taken up to the affine functions that annihilate its even zero-syndrome kernel, and chosen to vanish on the selected syndrome section. Write φ_j(t)=(-1)^λ_j(t).

Fix a character, the syndromes, and a nonzero coordinate coset j. For δ=rep_j+t, direction i translates the j-th inner syndrome and the zero-coset syndrome by i. Its multiplier on the Fourier coefficient is
```
φ_0(0) φ_0(i) φ_j(t) φ_j(t+i).
```
(The chosen sections remove the syndrome contribution from the character.) For δ inside the zero coset the same expression with j=0 holds without any syndrome shift, and the δ=0 equation is the total partition. Hence, for a nontrivial kernel character, divide by the common factor φ_j(t) and apply Walsh in t. The constraint is exactly that the vector of shifted indicator coefficients, multiplied by the fixed signs φ_0(0)φ_0(i), has Fourier support only where the Walsh transform of φ_j **vanishes**. This is the diagonalization of a convolution by φ_j. It retains the actual shifted coefficient vector, not merely its dimension.

If some coset has a φ_j with no Walsh zeros, the entire mode disappears. When r=2, every non-affine Boolean function on four points is a quadratic with nonzero mixed term and has Walsh magnitudes two at every frequency. A nontrivial kernel character has such a coset, so every spare mode is eliminated. For r=1 the inner kernel is zero. The trivial character test is precisely the Latin-line permutation condition proved in the four-direction case, and that argument works for every r: on each syndrome coordinate line, u↦u+f(s with that coordinate set to u) must be a permutation of S. Adding the sum of all free syndromes converts these line maps into one Latin hypercube per parity block.

## Explicit invisible mode at every r≥3

Let u=e₁ in S and choose only directions 0 or u according to the bit
```
η(x)=Σ_(s in the zero coordinate coset) s₂ s₃ x_s.
```
The derivative of s₂s₃ in direction u is zero. Hence η is unchanged by each two-direction toggle e_0+e_δ+e_u+e_(u+δ) of the cover equations (terms outside the zero coset carry coefficient zero). Picking direction 0 when η=0 and u when η=1 gives a legal saturated partner.

But toggling the four positions {0,e₂,e₃,e₂+e₃} preserves the parity and inner syndrome of **every** coset and reverses η. So no function of the inner syndromes and parity block alone can represent this partner. This is an exact threshold between the four-direction quasigroup regime and the larger-menu regime, not a classification of all Fourier-feasible partner indicators for a larger flat.
