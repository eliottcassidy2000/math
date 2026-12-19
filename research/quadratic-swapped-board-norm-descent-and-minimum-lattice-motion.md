# One quadratic swap: the exact norm obstruction and lattice repair price

This extends the [unramified prescribed-permutation test](https://github.com/eliottcassidy2000/absolute-shtuka/blob/f1dad5692417b6a4061e9e1f23c23c69cc6bad33/research/weil-unramified-projective-descent-with-permuted-labels.md) to a case with a closed local and global calculation. It is ordinary projective-line descent; the cross-prime statement starts with one specified common quadratic gluing datum.

Let L=K(δ), δ²=D, with σ(δ)=−δ, and λ in K minus 0 and 1. On the named board (0,∞,1,λ), prescribe that σ exchange 0 with ∞ and 1 with λ. The generic correcting map is J(x)=λ/x. A projective frame h in PGL₂(L) realizing the prescribed action exists precisely when λ is a norm from L. Indeed a representative H must satisfy σ(H)=s H J with J=[[0,λ],[1,0]], so iteration gives λ N(s)=1. Conversely if z σ(z)=λ, the explicit coordinate
`h(x)=δ(x−z)/(x+z)`
satisfies σ(h)=h∘J.

## Exact local motion

For p-adic fields, normalize valuations on L with value group Z. Put
`d(H)=v_L(det H)−2 min_(i,j) v_L(H_ij)`.
This is the gap between the two integral Smith exponents, independent of scalar representative. It is subadditive under multiplication (minimum entry valuations are superadditive), is invariant under σ, and d(H⁻¹)=d(H). Thus `d(h)≥d(J)/2=|v_L(λ)|/2` for every solution.

* **Unramified quadratic.** A solution exists iff the base valuation of λ is even, by the unit norm surjectivity and the valuation of a norm. Write v_K(λ)=2r. Rescale x by π^(−r) with π a common base uniformizer. The resulting swap has a unit numerator, so its cocycle is realized by a projective integral matrix by the unramified test. Composing with the scaling attains the lower bound |r|. For example, over Q₃(i)/Q₃, λ=3 is impossible and λ=9 is possible but costs one Smith step.
* **Tamely ramified quadratic (odd residue characteristic).** Assume λ is a norm and let r=v_K(λ). Choose δ with v_L(δ)=1. The explicit frame above has matrix [[δ,−δz],[1,z]], with v_L(z)=r and determinant 2δz. Its gap is 1+|r|. Every other solution differs on the left by an element of PGL₂(K), whose determinant valuation in L is even modulo a scalar square. Hence every solution has the same gap parity as this explicit frame. The lower bound |r| has the wrong parity, proving the exact minimum 1+|r|. For example λ=4 is a norm but requires one step over Q₃(√3), whereas over Q₃(i) it requires none. No general formula for wild ramification is asserted.

## A restricted cross-prime patch over Q

Given one quadratic number field L/Q and common λ, existence at all completions, including the archimedean place, implies existence of a global projective frame via the [cyclic Hasse norm theorem](https://www.cambridge.org/core/books/abs/local-fields/diophantine-equations/9256587C881E8A33770F3A4F09258855). This uses a fixed global norm datum: independent local permutations not induced by that datum are not covered.

There is also an integral lattice patch once a global frame h is known. For finitely many primes p, prescribe local frames h_p realizing the same cocycle, up to left PGL₂(Z_p), and use h at all other primes. Because the cocycles agree, g_p=h_p h⁻¹ belongs to PGL₂(Q_p), with the same interpretation in the split case via swapping the two factors. Choose a linear representative and set Λ_p=g_p⁻¹ Z_p², taking the standard lattice elsewhere. The intersection of these local lattice conditions inside Q² is a full Z-lattice with precisely those localizations. To check this elementary patch, choose an integer M supported at the finitely many primes with M Z_p²⊆Λ_p⊆M⁻¹ Z_p², and apply the Chinese remainder theorem to M⁻¹ Z²/M Z². If B is a basis matrix of the global lattice, B⁻¹ h differs from each h_p by a left integral projective change. This patches the allowed target lattices for the *one fixed* quadratic descent, not Frobenius operators across different charts or an absolute shtuka.
