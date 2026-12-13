# Every class function is a quadratic read on one projective Paley frame

Let G=PSL2(F_q), q≡3 mod 4, acting on the projective line. Give the determinant-one lifts their signed monomial matrices M by the quadratic-character switching rule. This is the same algebraic frame as the [signed return trace](a5_one_quadratic_spin_read_quaternionic_frame.md). Unlike that particular scalar, the **bank of all conjugation-invariant quadratic reads** loses no Frobenius class information. In fact every rational class function of any subgroup of G can be read as one such degree-two polynomial with rational coefficients, on the one signed matrix. The statement is finite and does not prove any prime inequality.

## Why two factors suffice

Let P be the unsigned permutation module on the line. The signed trace agrees, up to sign, with the unsigned fixed count: in the split semisimple case the two eigenvalues have the same quadratic character, in the unipotent case there is one eigenline, in the nonsplit case none, and the central lift is scalar. Squaring gives identical complex characters. Consequently M⊗M descends to G and, over C, affords the same representation as P⊗P. On ordered pairs the diagonal gives P and the distinct pairs form a single orbit with stabilizer the split torus T, of order m=(q−1)/2. Thus
```
M⊗M ≅ P ⊕ Ind_T^G 1.
```

Every complex irreducible of G has a T-fixed vector. Here is the whole check from the split column of the [PSL2(Fq) character table, Table II](https://www.pournaki.ir/Main%20Files/1-Papers/Accepted-1/3-pslq/pslq.pdf) (see also [Bonnafé, The Character Table](https://link.springer.com/book/10.1007/978-0-85729-157-8)). The average of the character over T gives these fixed-space dimensions:

* trivial: 1;
* Steinberg: 3, from (q+m−1)/m;
* principal series: 2, from (q+1−2)/m because the two nontrivial torus characters each sum to zero;
* ordinary cuspidal series: 2, from (q−1)/m, since the nonidentity split values are zero;
* the two exceptional half-degree characters: 1, since the nonidentity split values are zero.

For q=3 the torus is trivial and this claim holds directly. Thus every character of G occurs in M⊗M. Every irreducible of a subgroup H≤G occurs on restriction as well: induce it to G, pick an irreducible constituent, and apply Frobenius reciprocity.

## Readout, rational coefficients, and what degree means

For each irreducible of H, its isotypic projector in the squared representation commutes with H. Trace against that projector and divide by the positive multiplicity to get that irreducible character. The irreducible characters span all class functions. Such traces are linear in the entries of M⊗M, hence quadratic in the actual signed matrix M and invariant under sign of the lift. For a rational-valued function, the interpolation system on these integer entries has rational right-hand side. A complex solution implies a rational one by ordinary rational elimination. Averaging its coefficients over H gives a conjugation-invariant quadratic form without changing the values. Changing vertex signs transports those coefficients by the same squared basis change; the class score is unchanged.

In particular an integer-valued class index can be output with one scalar, or any given weighted Chebotarev stream can be read directly. The coefficient operator can be large, so this does not give a low-complexity decoder or a pointwise multiplier bound. This generalizes the explicit icosahedral orbital score rather than iterating Frobenius enough times to recover its order. No invariant linear polynomial can give a nonconstant projective score on both choices of lift, since −M changes its sign. The extra arithmetic work, such as proving the appropriate Landau sign or Euler-product cancellation, remains essential.


## Exact coefficient cost in the squared frame

Write f=Σ_π a_π χ_π and let d_π and m_π be the irreducible dimensions and the multiplicities of M⊗M on the chosen subgroup. Among coefficient operators B that read f as tr(B(M⊗M)), the sharp Hilbert–Schmidt cost is
```
min ||B||_HS² = Σ_π d_π |a_π|² / m_π .
```
Averaging B over the group cannot increase its norm or change the class score. The commuting operator on the π-block is then I_(d_π)⊗B_π, with tr(B_π)=a_π. Cauchy–Schwarz gives ||B_π||_HS²≥|a_π|²/m_π, attained on the scalar multiplicity block. This proves the exact minimum, including against non-invariant coefficient matrices. For the full PSL2 group the multiplicities in row order above are 2,4,2,2,1 since P is trivial plus Steinberg. For a rational f the least-norm coefficient operator may also be found by rational linear algebra (unique solution in the orthogonal complement of the kernel).

If one observed matrix is M+E with ||E||_HS≤δ, the score error of this optimal reader is bounded by ||B||_HS(2 sqrt(q+1) δ + δ²) by expanding the tensor square. This is a concrete rounding certificate for integer outputs, not a claim that the error bound is sharp in every perturbation direction.
