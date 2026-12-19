# Exactly which extension degrees keep a marked Markoff–Hurwitz comparison?

**Result.** For two fixed labeled exponent lists, the admissible moduli for equal joint monomial distributions are the divisors of one supernatural integer. For finite fields of fixed characteristic this gives an exact extension-degree test. If the rational row spaces disagree, the good extension degrees are bounded. In [Example 6.4 of Abdón–Oliveira–Capaverde–Pérez–Privitelli](https://arxiv.org/html/2612.27711v1#S6), the comparison survives over F_7 and over **no proper extension**. Already over F_49 the torus zero counts split, 2442 versus 2282.

## The divisor test

Let A,B be integer exponent matrices with the same number s of labeled monomials (their numbers of variables may differ). Include the constant column if desired. For equality of *normalized* distributions, no equality of the numbers of variables is needed. For equality of raw fibers one must also match the input torus sizes. For a field of size Q and m=Q−1, a generator identifies the log of the named evaluation vector with a uniformly distributed element in the row module of A over Z/m. Thus equality is exactly
```
L_A + m Z^s = L_B + m Z^s,
```
where L_A,L_B are the integer row lattices. Equivalently the labeled exponent kernels agree, by the perfect dot-product pairing mod m. The homogeneous row of ones sometimes used in the paper also works if included on both sides along with the constant column (the latter allows elimination of that row).

To test inclusion L_A ⊂ L_B + ell^a Z^s, transform the ambient coordinates by the unimodular change used for the Smith form of L_B. Its transformed generators are d_j e_j; put d_j=0 in missing directions. For each transformed generator of L_A, test each entry u_j:
```
v_ell(u_j) >= min(a, v_ell(d_j)),       v_ell(0)=infinity.
```
Perform the reverse test as well. Among both directions, take c_ell to be the minimum of v_ell(u_j) over entries for which v_ell(u_j)<v_ell(d_j) (empty minimum infinity). Then m passes iff v_ell(m)<=c_ell at every prime ell. This follows from the coordinate ideals above and CRT. The first bad power is ell^(c_ell+1).

Consequently, fix a base field F_q. At every ell not dividing q with finite c_ell, **forbid all extension degrees divisible by ord_(ell^(c_ell+1))(q)**. The remaining degrees, and only those, retain the same marked distribution. For the paper's total star-equivalence, run the test on each required prefix and take the minimum ceiling. This concerns marked comparison, not equality of an isolated hypersurface's zero count. It is horizontal in the finite-field tower, not the vertical lifting problem modulo powers of the characteristic.

There are two exact regimes:
- If the rational row spaces are equal, only finitely many primes have finite c_ell. Both lattices have finite index in the same saturation and their localizations agree away from those indices. Thus the degree test is a finite periodic sieve.
- If the rational row spaces differ, choose an integer relation z killed by one matrix but not the other. Any surviving m divides the nonzero gcd of the entries of the other matrix applied to z. The good degrees are finite, with q^r−1 no larger than that gcd. The relation gives the cutoff, the Smith test gives exact membership.

## The paper's Example 6.4

Its pure columns are 5V and 5I, with
```
V = [[1,1,4],[0,1,5],[0,0,1]].
```
After the unimodular row change by V^(-1), the pure columns match and the two mixed columns are (1,−4,1) and (1,2,1). The relation (0,−2,0,5) on the latter evaluates to (0,−30,0) on the former, so m must divide 30. Conversely the two matrices coincide mod 2 and 3, and mod 5 their pure columns vanish while the mixed columns are nonzero with the same kernel in the labeled inputs. Thus precisely the divisors of 30 pass. The prefixes already match by their upper triangular unimodular maps. Only 7^1−1 divides 30.

Direct point-count replay (columns are triangular affine, triangular torus, diagonal affine, diagonal torus):
```
F_7       48     36     54     36
F_49    2538   2442   2426   2282
```
The first row also shows why the paper's prefix comparison does not identify the two ordinary affine counts. To replay the second row, enumerate triples in F_7[t]/(t^2−3); 3 is a nonsquare. For each triple compare x^5+x^5 y^5+x^20 y^25 z^5+1 against xyz, and x^5+y^5+z^5+1 against xy^2z. Tally separately when all variables are nonzero.

## Archive bridge

The [archived projective degree screen](https://github.com/eliottcassidy2000/math/blob/c236b80e1b5f75a68e413dc93ce90bcf17387e85/research/project11_two_copy_projective_degree_direction_cap.md) uses the *same extension clock with the opposite test*: containment of a named field switches on at multiples of its degree, while exposure of a bad exponent power switches the comparison off at multiples of its order. The [older wedge/frieze return register](https://github.com/eliottcassidy2000/abstract-structures/blob/458f52ea27d27f6e8371b9407309e825eaf98dbf/abstract-concepts/wedge-frieze-cycle-return-gcd-certification.md) gives the common language of named divisibility returns. Neither comparison supplies an absolute shtuka or a Collatz descent argument.
## Coefficient handoff: every shared nonzero tuple over F_49

**Exact replay.** Over F_49 there is no shared nonzero coefficient tuple with equal torus counts. Exactly 1/96 of those tuples give equal affine counts. In all equality classes the torus counts are 2227 versus 2179, and the boundary adds 96 versus 144, so both affine totals are 2323.

Write the five shared coefficients in Example 6.4 as a_1,a_2,a_3,a_0,b, in the order of the three pure terms, the constant and the subtracted mixed term. Keep the original triangular coordinates when interpreting the affine boundary. On its torus make the substitution X=x, Y=xy, Z=x^4 y^5 z. The mixed term in these coordinates is XY^(-4)Z; the diagonal mixed term is XY²Z. Fifth powers are bijective because gcd(5,48)=1. Write C_i=a_i/a_0; absorbing each C_i uses exponent 29, the inverse of 5 modulo 48. The normalized mixed coefficients are therefore
```
u=(b/a_0) C_1^(-29) C_2^(4·29) C_3^(-29),
v=(b/a_0) C_1^(-29) C_2^(-2·29) C_3^(-29).
```
The ratio u/v=C_2³⁰ ranges uniformly over the subgroup of order 8, and v ranges independently over all 48 nonzero elements by varying b. Thus there are 384 equally weighted normalized classes, not 48^5 cases to enumerate.

For an exact replay use F_7[w]/(w²−3) and g=1+w, of order 48. For each nonzero triple X,Y,Z compute S=1+X⁵+Y⁵+Z⁵ and increment bins S·Y⁴/(XZ) and S·Y^(-2)/(XZ) in two separate histograms. Compare the first histogram at g^(i+j) against the second at g^i, for 0≤i<48 and j in {0,6,…,42}. Their differences range from −255 to 243, with minimum absolute difference 1. The difference 48 occurs just at (i,j)=(10,24),(10,36),(22,12),(22,24).

On the triangular boundary x=0 gives no roots. The y=0 boundary gives 49, and z=0 with x,y nonzero gives 47, as the named power maps are bijective and the pure coefficients are nonzero. On the diagonal boundary the mixed term vanishes; the fifth-power bijection and inclusion–exclusion give 3·49−3=144. Thus affine equality requires torus difference 48. A direct replay in original coordinates uses a_2=2w, b=4+2w and a_0=a_1=a_3=1, and gives precisely the counts above. The claim is about the first extension, not the absence of torus ties in every larger field.

## A Fourier certificate over coefficient space

For any finite field of size Q, m=Q−1, take two lists of L labeled monomials in n variables. Augment each exponent matrix by the row of ones, and take its kernel K_F or K_G modulo m. For all shared coefficients independently uniform in the nonzero field elements, write N_F,N_G for the two torus counts. Then
```
E[(N_F−N_G)²] = m^(2n+2−2L) ∑_(α in K_F △ K_G) Q^(s(α)−2),
```
where s(α) is the number of nonzero character coordinates. In particular equality for *every* shared tuple is equivalent to equality of the augmented kernels. A sum of squared differences detects the lost named relations, although a single tuple may not.

Indeed, take the unnormalized multiplicative Fourier transform in the coefficients, using the equation that their monomial-weighted sum is zero (absorb any fixed minus sign into its labeled coefficient). At a torus input, change variables by multiplying each coefficient by its evaluated monomial. Summing over inputs multiplies the hyperplane transform by m^n on the exponent kernel and gives zero off it. The hyperplane transform vanishes unless the product character is trivial, by scaling all coefficients. At a nontrivial parameter with trivial product, additive orthogonality gives m/Q times the product of the individual Gauss sums. Their squared magnitudes are 1 for a trivial character and Q otherwise. Parseval, normalizing by the coefficient-space size twice for the mean-square statistic, gives the formula. The all-trivial coefficient cancels.

For this example with Q=7^k and 4 not dividing k, 5 is a unit modulo m. The two kernels are generated, in coefficient order (a_1,a_2,a_3,a_0,−b), by (−1,4,−1,−7,5) and (−1,−2,−1,−1,5). They have m elements each and intersect when 6 times the shared parameter vanishes, giving 6 elements. Outside the intersection every character has full support, except for two order-four parameters on the first side when k is even. With δ=2 in that case and δ=0 in odd k, the second moment is [(2(m−6)−δ)Q³+δQ²]/m². At Q=49 its product with 384 is 1,608,670, the direct sum of squared differences from the independent coefficient histograms. The general kernel-sum formula also applies when 4 divides k.
