# Exactly which quadratic zero sets lift to honest amplitude-four Walsh spectra?

Let $Z\subset\mathbb F_2^d$ be a proposed zero-frequency set. There exists an **integer** spatial function whose transform is zero on $Z$ and is $+4$ or $-4$ at every other frequency if and only if the indicator of $Z$ has:
1. Boolean degree at most two, and
2. essential dimension at most five (it is a pullback from a quotient of dimension at most five).

Thus the degree condition from the Reed–Muller bridge is necessary but not sufficient by itself. The missing invariant is the number of directions the quadratic actually uses. Equivalently, its alternating polar form has rank at most four, with at most one additional linear direction from its radical.

## Necessity

The degree bound is the affine-flat parity test: summing the spectrum over a translated affine three-flat gives an integer multiple of eight by character orthogonality, so the zero-set indicator has even parity on every such flat. This is the vanishing of all third Boolean differences.

If $Z$ is nonempty, shift one zero frequency to zero by multiplying the spatial function by a character; it is still integer and is now balanced. The [cap-five rank theorem and energy gap](slack_seminar_walsh_cap_five_low_energy_exact_shapes_20261210.md) bound its spatial support to affine rank at most five (the [energy-12 dictionary](slack_seminar_walsh_cap_five_energy_twelve_complete_normal_forms_20261210.md) supplies the highest nontrivial energy). Translate the spatial support through the origin, which only changes the spectrum's signs. The zero set is then constant on the cosets of the annihilator of that at-most-five-dimensional space. Empty and full zero sets satisfy the conclusion directly.

## Sufficiency: a sign lift, not just a weight calculation

Reduce to the effective dimension $r\le5$; once lifted there, the signed frequency function pulls back to the original space and its spatial inverse embeds in the dual subspace. In effective dimension at most two every choice of signs gives integral inverse, since $2^r$ divides four.

In dimension three the inverse is integral as soon as the signed frequency function divided by four has Fourier sums even. The number of required nonzero values is even (a Boolean polynomial of degree at most two on three variables has even weight), so any signs work.

In dimension four let $U$ be the required nonzero set. Its cardinality is even, and the XOR of its labels is zero: for each coordinate the parity of that coordinate's count in $U$ is the full sum of a Boolean polynomial of degree at most three on four variables. For signs $\epsilon_x\in\{\pm1\}$ choose $\sum_{x\in U}\epsilon_x\equiv0\bmod4$, which is possible for even $|U|$. Every Walsh sum agrees with this sum modulo four, since the parity of the number of sign changes under any character is the character of the zero XOR. Multiplying by four gives the required integral inverse on sixteen labels.

In essential dimension five, the quadratic has polar rank four and one independent linear radical direction. Pairing the polar directions and absorbing the remaining linear terms by translation puts the nonzero set into graph form
\[
 z=x_1x_2+x_3x_4+c
\]
in five coordinates. Give the point over $x$ the sign $(-1)^{x_1x_2}$. For a frequency with last coordinate zero the character sum is the four-variable Walsh transform of $(-1)^{x_1x_2}$. With last coordinate one it is the transform of $(-1)^{x_3x_4+c}$. Each factors into a two-variable quadratic transform (values $\pm2$) and a two-variable trivial factor (values zero or four), and hence takes values only $0,\pm8$. Multiplying by four produces multiples of 32, exactly the divisibility required for the integer inverse.

The last construction uses two rank-two quadratic pieces whose individual signed sums have enough divisibility. The modulus-four sign information is not present in the unsigned Reed–Muller condition alone.
