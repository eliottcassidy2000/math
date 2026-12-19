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
* **Tamely ramified quadratic (odd residue characteristic).** Assume λ is a norm and let r=v_K(λ). Choose δ with v_L(δ)=1. The explicit frame above has matrix [[δ,−δz],[1,z]], with v_L(z)=r and determinant 2δz. Its gap is 1+|r|. Every other solution differs on the left by an element of PGL₂(K), whose determinant valuation in L is even modulo a scalar square. Hence every solution has the same gap parity as this explicit frame. The lower bound |r| has the wrong parity, proving the exact minimum 1+|r|. For example λ=4 is a norm but requires one step over Q₃(√3), whereas over Q₃(i) it requires none. The exact wild correction is given below.

## Wild quadratic motion: the different is exactly the additional cost

In fact the same swapped board has a formula in **every** quadratic extension of p-adic fields. If λ=zσ(z) and e is the ramification index, put r=v_L(z)=e·v_K(λ)/2. Then
```
minimum Smith gap = |r| + v_L(Different_(L/K)).
```
There are exactly e minimizing frames up to left integral projective equivalence over K. For example, with λ=9 over Q₂ the costs are 2 in Q₂(i) and 3 in Q₂(√2), even though the same norm witness z=3 works in both. The unramified and tame formulas are the different exponents zero and one.

**Proof.** Every frame realizing the swap differs from the explicit frame by a left PGL₂(K) element. Thus, after choosing a scalar representative, its two rows are
`(w_i, z σ(w_i))`, i=1,2, with w_1,w_2 any K-basis of L. The least entry valuation is m+min(0,r), where m=min_i v_L(w_i). Now replace both w_i by π_L^(−m)w_i. This multiplies the two columns by scalars of equal valuation, leaving their Smith gap unchanged. The resulting w_i are integral and at least one is a unit.

Write O_L=O_K+O_K θ in an integral basis containing 1, and express the normalized w_i in that basis with coefficient matrix C over O_K. The frame determinant has valuation r+v_L(θ−σθ)+e v_K(det C). Hence its gap is |r|+v_L(θ−σθ)+e v_K(det C). The final term is nonnegative and vanishes exactly when the two normalized w_i form an integral basis. The factor θ−σθ generates the different: trace of (a+bθ)/(θ−σθ) is b, and trace after multiplication by θ is a+b·Tr(θ), so the trace dual of O_L is exactly (θ−σθ)^−1 O_L.

Equality therefore corresponds precisely to the O_K-lattice spanned by the original w_i being a fractional ideal π_L^m O_L. Left integral changes preserve that lattice, and the only common scalars preserving these fixed-z representatives lie in K (compare a nonzero first entry with its conjugate second entry). K-scalars change m in steps of e. This gives the e classes and describes all minimizers, with no assumption about residue characteristic. The formula is for the prescribed quadratic swap, not arbitrary wildly ramified marked permutations.

## A restricted cross-prime patch over Q

Given one quadratic number field L/Q and common λ, existence at all completions, including the archimedean place, implies existence of a global projective frame via the [cyclic Hasse norm theorem](https://www.cambridge.org/core/books/abs/local-fields/diophantine-equations/9256587C881E8A33770F3A4F09258855). This uses a fixed global norm datum: independent local permutations not induced by that datum are not covered.

There is also an integral lattice patch once a global frame h is known. For finitely many primes p, prescribe local frames h_p realizing the same cocycle, up to left PGL₂(Z_p), and use h at all other primes. Because the cocycles agree, g_p=h_p h⁻¹ belongs to PGL₂(Q_p), with the same interpretation in the split case via swapping the two factors. Choose a linear representative and set Λ_p=g_p⁻¹ Z_p², taking the standard lattice elsewhere. The intersection of these local lattice conditions inside Q² is a full Z-lattice with precisely those localizations. To check this elementary patch, choose an integer M supported at the finitely many primes with M Z_p²⊆Λ_p⊆M⁻¹ Z_p², and apply the Chinese remainder theorem to M⁻¹ Z²/M Z². If B is a basis matrix of the global lattice, B⁻¹ h differs from each h_p by a left integral projective change. This patches the allowed target lattices for the *one fixed* quadratic descent, not Frobenius operators across different charts or an absolute shtuka.
