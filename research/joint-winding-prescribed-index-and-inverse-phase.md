# Prescribing the named-bank index leaves a modular inverse as the repair cost

The [index-two construction](https://github.com/eliottcassidy2000/absolute-shtuka/blob/e6a2a5203f5cacfc0e29f0fca8e405f83b62f013/notes/joint-clock-index-two-already-forces-full-cancellation.md) extends to **every prescribed index Δ≥2**. It distinguishes a lattice index from the residue phase needed to repair it. This uses the same one-prime marked clock model, not a height statement for a global comparison.

Let d≥2, b≥max(3,Δ), and gcd(b,Δ)=1. On d+1 rings of equal length Mb sharing one vertex, take the windings e_i+b e_(i+1) for i<d, Δ e_d, and b e_1. All are legal with those lengths. The first d columns have determinant Δ. The other full-rank d-column determinants are Δ b^i for i<d and b^d in absolute value (replace successive columns and use the inverse of the lower-bidiagonal matrix). Thus the first d named rows after tree elimination have the **least possible index Δ**, but the gcd of all indices is one. The full bank saturates without a basis of actual named rows.

Let z count signed visits to b e_1 in a unit repair. The remaining circulations are forced:

    u_i=(−b)^(i−1)(1−bz) for i<d,
    u_d=(−b)^(d−1)(1−bz)/Δ.

Thus z≡b⁻¹ mod Δ. Choose the least absolute signed representative z_* of this class, preferring a positive representative in a tie. This minimizes both |z| and |1−bz|: changing absolute value by at least one costs at least b−2 in the latter. The exact physical length is therefore

    Mb [ |z_*| + |1−b z_*| (Σ_(i=0)^(d−2)b^i + b^(d−1)/Δ) ].

No connector cost is hidden in the formula, since all rings meet. For each fixed Δ≥2 choose b≡1 mod Δ. Then z_*=1 and the full saturation exponent Θ_d,Δ(N(N/M)^d) is attained. In contrast a unimodular named bank pays only Θ_d(N(N/M)^(d−1)) in the worst case. The jump from index 1 to index 2 is already real; it does not require entering a high-index regime.

Even when Δ grows, the read depends on its marked inverse, not just on Δ: when b≡1 (mod Δ) the multiplicity z_* is one, whereas for odd Δ and b≡−2 (mod Δ) it is (Δ−1)/2. These have the same bank index and the same limiting winding scale when b≫Δ, but substantially different repair lengths. This is a small exact model of why recording the order of the residual quotient cannot choose the common integral representative.
