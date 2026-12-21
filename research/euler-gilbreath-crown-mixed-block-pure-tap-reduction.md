# One bordered matrix governs mixed Gilbreath crown surgery

This combines the [unimodular hidden inventory bank](https://github.com/eliottcassidy2000/math/blob/b489b4e08a3e7edf472535e520b2ed81072d93d5/research/shannon-gilbreath-crown-unimodular-inventory-bank-arbitrary-boolean-surgery.md) with the [reciprocal pure-tap law](https://github.com/eliottcassidy2000/math/blob/b40c11dd6de414988393b662e54299e0ab5652b8/research/euler-gilbreath-crown-coherent-reciprocal-edits.md).

Let S be the strict anonymous crown on K≥4 sites and m≥3 colors, r=mK and D=mK(K+1)/2−K². Select k hidden addresses from Shannon's bank, and call the vector of their coefficients y. Make symmetric edits B on those k addresses (B can also be nonsymmetric if only the pure taps are symmetric). At each hidden address j, add a weight w_ij to both directed cells connecting it to pure inventory Ke_i; put s_j=Σ_i w_ij. There are no other edits. In particular the pure inventories are in the visible bank, not among the selected addresses.

Then the nonzero integer Smith factors of the edited crown are r−1 units, together with the nonzero factors of the concrete small matrix

    [ D    s^T ]
    [ s     B  ].

The slogan is precise: keep the whole matrix on the mixed addresses, but only the signed sum of pure taps incident to each address.

## Proof over every modulus

Use the integral inventory basis (visible evaluations, zero-marginal hidden vectors). A mixed coordinate function vanishes on every visible basis vector and reads exactly the corresponding hidden coordinate, whereas pure evaluation kills the hidden module. Thus C, the original visible r-dimensional symmetric core, couples to y through the same pure vectors as before. For fixed y, let t_i=Σ_j w_ij y_j. The visible equation is Cx=−Σ_i t_i u_i, with u_i the pure coordinate vector on the visible bank. It is equivalent to the inventory equations on the whole simplex, because the visible evaluations interpolate all additive functions integrally.

Work modulo any positive integer n. Let v be the mass of x, m_i(j) its marginals, and F_i(z)=Σ_{j>K−z}m_i(j). The visible equation says

    v − Σ_i F_i(a_i) = −Σ_i t_i 1[a_i=K].

The common-affine argument, valid over Z/n by moving one unit at a time, yields F_i(z)=λz+t_i·1[z=K] and v=Kλ. In particular, since K≥2, m_i(K)=F_i(1)=λ for every i. The mass constraints hold automatically, while the sum of the first moments must equal Kv. This gives Dλ+Σ_i t_i=0. These are the entire marginal constraints: their integer solution lattice is the saturated marginal image, as follows from the integral inventory basis (or the same common-affine relations and saturation). The lattice of those constraints is saturated and has rank r; reducing its integral parametrization imposes exactly the same constraints over Z/n, since the defining constraint matrix is split surjective, using marginal variables at j=0 and j=1. Therefore each allowed λ gives exactly one visible x.

The hidden equations now read By+sλ=0. The kernel modulo n is thus in bijection with the kernel of the displayed small matrix and the unused free coordinates. The kernel sizes at every prime power give the claimed Smith list, including any lost ranks.

## Two Boolean constructions at eight sites

The 11 balanced hidden addresses have an all-one block, so any prescribed binary T may be installed as B=−T. At any selected address, tapping a pure color where the hidden inventory is positive adds a forbidden reciprocal pair, making that s_j=1.

* Reserve one address as a repair and use the other ten for an arbitrary 10×10 binary T. There are no mixed edits incident to the reserved address. The small core splits as a unimodular two-by-two block and −T: the old 44 disappears, and every invariant of T survives independently. For symmetric Boolean edits, take T symmetric.
* On k of the balanced addresses, remove only the mixed diagonal and add a reciprocal tap at each. Here B=−I_k and s is all ones. Eliminating the unit block leaves the single factor D+k, so every factor from 45 through 55 occurs at eight sites this way.

These are exact finite relation surgeries. They neither realize those edits by adjacent primes nor certify the leading Gilbreath value.
