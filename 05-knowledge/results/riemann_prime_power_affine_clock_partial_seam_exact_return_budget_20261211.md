# The first missing cyclotomic seam prices a prime-power clock return

Extends [the one-digit affine seam](https://github.com/eliottcassidy2000/math/blob/237a38b9d744da8f188e6239245dc6af9f443534/05-knowledge/results/riemann_affine_clock_integral_cyclotomic_seam_return_digit_20261211.md). Compare [Gauss's normalization Smith entries](https://github.com/eliottcassidy2000/math/commit/253c12fe563a07a87bf343f85358c30d1e4cf494), which measure the additive cost of splitting all branches. The question here is different: which seams are needed for an unmarked scalar return?

Let N=p^a, U=C_N, H=(Z/N)^×, and use the N-address affine deck for U⋊H. For any nonempty S⊆{0,…,a}, set F_S(x)=∏_(j∈S) Φ_(p^j)(x), with Φ₁=x−1, and set M_S=Z_p[x]/(F_S). Translation acts by multiplication by x, scaling by substitution x↦x^u, u∈H. A partition of the cyclotomic levels gives the lattice direct sum of its blocks M_S. A return is an equivariant map from M⊗Z_p[deck] to M, composed with its canonical constant copy.

**Theorem.** Define c(S) as follows:
* If 0∉S and s=min(S), then c(S)=s−1.
* If 0∈S, then c(S) is the largest t with {0,1,…,t}⊆S.

On M_S the exact ideal of achievable scalar returns is p^(a−c(S))Z_p, even retaining all noncommuting affine scalings. For any partition of *all* levels, the total scalar ideal is consequently p^(a−t)Z_p, where t is the largest initial segment sitting in the block of level zero. Gluing any higher branches that do not extend that segment cannot improve the scalar budget.

## Lower bound from the derivative of the block polynomial

Let A=M_S⊗Q_p, a product of cyclotomic fields with distinct eigenvalues. The trace dual of M_S under the sum of the field traces is F_S'(x)⁻¹M_S. The Lagrange-coefficient proof of the derivative trace dual works verbatim for this separable product algebra. Write a linear operator as a sum of rank-one maps y↦b Tr(cy) with b in the lattice and c in that dual. On translation conjugating and summing over U, every nonidentity embedding term in the trace vanishes: for any eigenvalue x_i in a target component, summing (x_i/x_j)^r over 0≤r<N gives zero for x_j≠x_i and N for x_j=x_i. Thus the unrestricted translation norm image is precisely multiplication by
```
N F_S'(x)^(-1) M_S.
```
Here the inverse is taken in the rational algebra, not necessarily the lattice. A scalar d is in the image iff d F_S'(x) ∈ N M_S. Since the derivative is already of degree below deg F_S, this is ordinary divisibility of all its coefficients in the power basis.

For 0∉S, s=min(S), the polynomial is in y=x^(p^(s−1)). After removing the factor p^(s−1) from its derivative, the derivative in y is not zero mod p: in characteristic p that polynomial is (y−1)^E with E=(p−1)∑_(j∈S)p^(j−s) not divisible by p. If 0∈S, the initial segment 0,…,t multiplies to x^(p^t)−1 and all other factors are polynomials in x^(p^(t+1)). The derivative of the first factor contributes p^t times a polynomial nonzero mod p; the other derivatives are divisible by p^(t+1). These give exactly the two values of c(S). Requiring more symmetry cannot weaken this lower bound.

## The full affine stabilizer still attains the bound

Unlike the tame complement at a=1, H may have p-torsion, so averaging to enforce equivariance is not justified. Instead write F_S(x)=Q(x^(p^c)). The power basis decomposes canonically by exponent residues modulo p^c. Each unit substitution x↦x^u preserves the residue-zero summand and permutes all residue summands; reductions modulo Q likewise preserve each residue class. Projection onto the residue-zero summand therefore commutes with the entire point stabilizer H.

Translation by x cyclically permutes the residue classes (it is invertible since x^N=1). The conjugates of this projection through one round of p^c residues sum to the identity, and summing over all N translations gives p^(a−c) times the identity. This produces an affine-equivariant return at the lower bound, using no chosen endpoint or division by a nonunit.

For a direct sum of blocks, the block-diagonal return constructs the common least scalar. Conversely projecting each possible return to the corresponding diagonal block forces each scalar divisibility separately. In a partition the block containing level zero has c=t, while every other block begins at s≥t+1 and hence c=s−1≥t. This establishes the global budget.

For a 25-address clock, the partitions {0}|{1,2} and {0,2}|{1} both need scalar 25; {0,1}|{2} needs 5; and {0,1,2} permits 1. Thus gluing two equally large sets of rational branches can have different effects. The form F_S=Q(x^(p^c)) and the derivative content were checked exactly for every nonempty subset through a=4 at p=3,5,7 (168 checks).

This statement is for power-basis cyclotomic block orders on a specified affine deck. It neither classifies arbitrary stable lattices nor supplies a global absolute-shtuka comparison.
