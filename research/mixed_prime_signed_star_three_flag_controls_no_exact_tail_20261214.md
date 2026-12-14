# Three one-bit control curves recover all signed sheets, with no exact readings

Let a bank of at least two distinct sheet primes be split into positive A and negative B. Choose two known distinct primes larger than every hidden sheet. Observe only the full-denominator flag of the signed singleton star after (i) adding the positive control alone, (ii) adding the negative control alone, and (iii) adding both controls. These three integer-center bit curves determine both sign groups and their ranks. **No exact tail reading is required**, and empty or singleton sign groups are allowed. The original bank need not be observed.

This extends [Hadamard's signed-star tomography](https://github.com/eliottcassidy2000/math/blob/7fc2521dfb3a19fb7762f7f874ba3540428dc3e7/research/mixed_prime_signed_star_rank_blind_two_curve_tomography_20261214.md): his two-curve version uses exact costs, and his one-bit variant uses a small control, excludes one singleton lane and retains one exact tail read.

## Reconstruct the missing corner over F₂

Use the signed-star histogram identity from that work. For a sign set J write P_J=∏(1+X^p), and G_J for its subset residual polynomial (sum of selected primes minus the maximum, including empty residual zero). A star's flag second differences produce H=G_B(X)G_A(X^−1) over F₂. Set A*=G_A(X^−1), U=P_A(X^−1), B₀=G_B(X), V=P_B(X). A large added control adds P to its group's G. The three observed Laurent polynomials are
```
H₊ = B₀(A*+U),     H₋ = (B₀+V)A*,     H± = (B₀+V)(A*+U).
```
When both groups are nonempty, their augmented G polynomials are nonzero: for any group of size at least two, the top residual has coefficient one. Therefore H±≠0 and exact Laurent division gives
```
H = H₊ H₋ / H± ,
Z = H± + H₊ + H₋ + H = VU .
```
Even if an unchanged group is a singleton and its own G vanishes, these formulas hold. The extreme exponents of Z give Σ B and −Σ A (highest and lowest, respectively); each extreme is unique. Finally (H+H₊)/Z=G_B/P_B, and reflecting (H+H₋)/Z gives G_A/P_A.

If H±=0, exactly one original sign group is empty. For example if A is empty, H₊=0 while H₋=G_{B+negative control} is nonzero; decode its unsigned flag polynomial by [top-degree peeling](https://github.com/eliottcassidy2000/math/blob/9f181cc3814f47ba96260329f5fc5e44f4161109/research/mixed_prime_sheet_bank_inverse_from_star_denominator_parity_20261214.md), which loses only its largest prime, namely the known control. If B is empty, reflect H₊ and use the corresponding argument. Thus neither a zero original histogram nor an originally missing sign group causes ambiguity.

## Decode a ratio from its degree at infinity

For a nonempty group J={p₁<…<p_j}, cancel the two copies of the zero-length prefix term in characteristic two:
```
R_J=G_J/P_J = Σ_{i=1}^{j−1} 1/∏_{l=i+1}^{j}(1+X^p_l).
```
If j≥2 the unique shortest suffix starts with X^(−p_j) at infinity. So p_j=deg(denominator)−deg(numerator), unchanged by cancellation. Peel by
```
R_{J without p_j} = (1+X^p_j) R_J + 1.
```
The ratio 0 denotes the final singleton; subtract the already peeled primes from the recovered sum to find it. The ratio 1 denotes an empty group. This uses polynomial arithmetic only, not integer or polynomial factoring. One can collect the flag curves on a finite interval using any sum bound from the known controls, as all residuals are bounded by the sum of smaller available primes.

[Replay](./mixed_prime_signed_star_three_flag_controls_replay_20261214.js): exact characteristic-two coefficient tests on 2,172 signed banks of size at least two from the first seven primes (840 with a singleton sign group, 240 with an empty sign group), with positive control 19 and negative control 23. The replay tests the histogram identities and integrates a representative of the flag's affine class; the decoder depends only on second differences. This is a finite exact reconstruction theorem for the marked cycle-trade model, not an extremal graph result for #600.
