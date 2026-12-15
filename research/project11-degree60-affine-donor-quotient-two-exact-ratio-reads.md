# Two exact scalar reads on the repaired degree-60 donor quotient

Use [Hadamard's shared-axis lift](https://github.com/eliottcassidy2000/absolute-shtuka/blob/1b9a96ef2512e691c073491cd631c01cb9c23d64/notes/project11-degree60-witt-line-shared-axis-hensel.md) and [Euler's coefficientwise determinant](https://github.com/eliottcassidy2000/math/blob/330d27c9dd807d78bbc2f344258b918a14b40fe3/research/project11-degree60-general-donor-hensel-graph.md). The packet is marked at phases 0,21,27 and has donor W congruent to Y in the unramified degree-five ring O. In the basis 1,Y,...,Y⁴, write W=Y+5Σu_iY^i. The first arm keeps its normalization. The chord ratio is ρ(W)=(σ²W−W)/(σW−W), where σ is Witt Frobenius on O and the denominator is a unit.

## Remove precisely the two affine degrees of freedom

Translation and nonzero base scaling W↦aW+b preserve ρ. Among the donors reducing to y, take a∈1+5Z5 and b∈5Z5. There is exactly one such change whose result has constant coefficient zero and Y coefficient one: take a=(1+5u₁)⁻¹ and b=−5au₀. The exact line condition depends only on ρ, so it is preserved.

Conversely equal ratios imply exactly this equivalence. Put D=σW−W. The equation ρ−1=σD/D makes D'/D fixed by σ for equal ratios. Thus D'/D=a∈Z5 and W'−aW=b∈Z5. Their residues give the stated smaller affine group. The same argument works modulo 5^k: the fixed ring of the Witt Frobenius on O/5^k is Z5/5^k (apply Frobenius to each Teichmüller digit). Hence full ratio agreement and normalized donor agreement occur at exactly the same precision.

Euler's equation after this normalization still has a simple root in u₃ for every u₂,u₄. Therefore the actual two-parameter space has a unique normalized repaired donor and normalized first arm for each (u₂,u₄)∈Z5². It is not a four-dimensional family of distinct ratios.

## Two named coefficients read the whole ratio

Let ρ₀=ρ(Y), not necessarily itself the ratio of an exactly repaired marked line. Read just the constant and Y² coefficients of (ρ(W)−ρ₀)/5 in the fixed basis. In mod-five notation σ sends y to y+1. A first-order quotient expansion, using D≡1 and ρ₀≡2, gives
```
(ρ(W)−ρ₀)/5 ≡ (σ−1)²(u₂ y²+u₃ y³+u₄ y⁴) mod 5.
```
The second differences are 2, 6y+6, and 12y²+24y+14. Euler's repairing condition is u₃≡2u₄², so the two reads reduce to
```
r₀ = 2u₂ + 2u₄² + 4u₄,     r₂ = 2u₄      (mod 5).
```
This is bijective on F5², with determinant 4 for its Jacobian. The coefficientwise Hensel graph is differentiable with integral Taylor coefficients on each residue ball: one can either apply the multivariate Hensel lemma to the two reads together with the divided determinant in unknowns u₂,u₃,u₄ (nonzero Jacobian determinant), or lift one digit at a time using the same three equations. Thus every pair of reads in Z5² comes from exactly one normalized donor and determines the entire chord ratio and normalized first arm. The proof works at every precision: two k-digit reads identify precisely the 5^(2k) normalized donors modulo 5^(k+1) that repair to full precision. One k-digit scalar read cannot identify all of them, regardless of its selection rule.

For a coordinate-free contrast, an abstract candidate λ=ρ−1≡1 in O is a degree-five donor ratio exactly when N(λ)=1 and the sum of the five successive partial norm products (starting with 1 and ending with λσλσ²λσ³λ) is zero. Necessity follows from applying σ repeatedly to D. For sufficiency multiplicative Hilbert 90 gives an element D with σD/D=λ, which can be made a unit by base scaling since the extension is unramified. Multiply by a base unit to make its residue 1. The second condition is then exactly Tr(D)=0. The image of σ−1 on O is the trace-zero lattice: modulo five its rank is four, and the trace is surjective; Nakayama applied to the trace kernel proves equality on O. Solve σW−W=D and add a base constant to make W≡y. This abstract ratio condition does not impose the first-arm determinant; the two named reads above are for the locus where that separate condition is met.

This is a local reconstruction in the supplied degree-60 diagram. It does not show that the released selector chooses that diagram, produce an integral pivot across primes, or construct an absolute shtuka.
