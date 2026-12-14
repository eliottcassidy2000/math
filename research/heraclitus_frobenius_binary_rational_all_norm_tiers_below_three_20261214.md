# All binary rational clock norm tiers below three

**Proved.** For an augmentation-one common rational Frobenius operator on G=(C₂)^d, use the sum of absolute coefficients in the marked shift basis (equivalently the real circulant row-sum norm). Below 3 the attainable norms are exactly
```
1, and 3−2^(2−r) for 2≤r≤d.
```
For each r≥3 the phase on the dual cube is an affine sign times a single sign change on an affine **codimension-r flat**, normalized at the identity character. In physical coordinates the operator lives on an actual affine **r-flat**, not just a section that projects onto one. There are exactly 2^(d+r) [d choose r]_2 such operators at that tier; the rank-two tier has 2^d [d choose 2]_2. In particular the next tier after the known 5/2 is 11/4 on an actual four-flat, with exactly 16·2^d [d choose 4]_2 instances.

This extends [Hadamard's rigidity of the first two tiers](https://github.com/eliottcassidy2000/math/blob/c49c85daa83076051bf3c0facc35c9b1263af70e/research/rule90_elementary_clock_first_norm_tiers_rigidity_20261214.md) and the [Kakeya norm gap](https://github.com/eliottcassidy2000/math/blob/756c66c6147a4f776e226217feb5a640f47d9892/research/heraclitus_frobenius_common_rational_kakeya_real_norm_gap_20261214.md). Write the Fourier signs as (−1)^f for Boolean f with f(0)=0. On a dual affine flat the induced norm cannot increase: modulation preserves absolute coefficients, then quotienting sums the coefficients within each fiber.

## Odd cube signs: a gap all the way to three

On an r-flat of n=2^r points, r≥3, suppose the Boolean weight is odd. Every unnormalized Walsh magnitude b is at least 2 and is 2 mod 4. If the largest magnitude is n−2, the word differs from an affine sign in exactly one place; its Walsh magnitudes are n−2 once and 2 everywhere else, for norm 3−4/n. Otherwise b≤n−6. By Parseval Σ b²=n² and the pointwise inequality (b−2)(b+2)≤(n−4)(b−2), we have
```
(n−4) Σ(b−2) ≥ n²−4n, hence Σ b ≥ 3n.
```
So **any** odd word with norm below 3 is a one-point sign change of an affine sign. This is a moment budget with no enumeration.

## Glue all parallel affine slices

If f has Boolean degree r≥3, split the dual variables into x∈F₂^r and z in a complement, choosing x along the variables of a nonzero degree-r monomial. In each x-slice the top x coefficient is 1: no term containing all x and a z can occur. Each slice therefore has odd weight. If the full norm is below 3, every slice is a one-point flip of an affine sign by the preceding lemma, with one large Walsh mode of magnitude 1−2/n and the other magnitudes 2/n.

All these distinguished **frequencies** are identical. Take two different slices and restrict to their common affine (r+1)-flat. Its norm is the sum of the entrywise maxima of the absolute Walsh spectra of the two slices, by (|a+b|+|a−b|)/2=max(|a|,|b|). Distinct distinguished modes would give 4−8/n≥3. After removing the common linear x-phase, the Boolean function therefore has the form
```
f(x,z) = h(z) + product_i (1+x_i+g_i(z)),
```
where g(z) is the one flipped address in its slice. The coefficient of the product of all x except x_i is 1+g_i(z). Since the total Boolean degree is ≤r, each g_i is affine. The invertible affine substitution x↦x+g(z) then makes f the sum of a single-point flip on F₂^r and h(z). Real Fourier ℓ1 norms multiply across this direct product. If h were nonlinear, its norm would be at least 2 by the binary plane gap, giving norm at least 5. Thus h is affine. Undoing the affine substitution proves the claimed flat shape on the dual, and the physical support is its annihilator, translated by the linear phase.

For degrees ≤2 use the standard alternating polar form: a rank-2j quadratic has norm 2^j by its hyperbolic-pair decomposition, so only 1 and 2 can occur below 3. The rank-two count is the earlier classification. At r≥3, the number of affine codimension-r dual flats is 2^r [d choose r]_2, and each takes 2^d normalized linear-phase choices. They cannot duplicate: the symmetric difference of two such flats has size ≤2^(d-r+1)<2^(d−1), whereas every nonzero affine difference has at least 2^(d−1) points.

As a finite check, exhaustive Walsh enumeration over the 32,768 normalized sign words in d=4 gives counts 16, 560, 1920, 256 below 3 at norms 1, 2, 5/2, 11/4 respectively. The proof does not claim a classification at 3 or above. It restricts marked rational circulants, not general Chan–Pak path networks, prime-gap folds, or absolute shtuka descent.
