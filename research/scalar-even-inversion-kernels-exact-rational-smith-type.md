# Full rational Smith type for a central binary extension of odd inversion kernels

Let (G=C_m\rtimes C_{2^k}), with m odd, k≥2, acting by inversion. The [odd-kernel law](https://github.com/eliottcassidy2000/math/blob/db74c60e8a96590fbc45dbd142cef08debbb26f8/research/scalar-inversion-composite-kernel-schur-prime-power-conductors.md) gives scalar saturation and specifies the individual Schur parity constraints. The [central binary product formula](https://github.com/eliottcassidy2000/math/blob/9257d56333f33ab253130e80ea83d59ad0491933/research/scalar-character-defect-central-binary-product-exact-smith.md) reduces the actual rational defect of (C_2\times G=C_{2m}\rtimes C_{2^k}) to
`(M_G/R_G) ⊕ (Z₂^(2-adic mark count)/R_G)`.
Here and below the full mark lattice means one coordinate per rational class. The following computes all Smith factors, not merely the two indices.

## Smith recipe

For each nontrivial odd conductor e|m, let J_e be the set of Schur-bad indices:
* (J_e=\{1\}) if e has at least two prime divisors;
* (J_e=\{1\}\cup[\nu_p,k-1]) if e is a power of p, with the established threshold ν_p. An empty interval contributes nothing.

Put (B=\sum_{e>1}|J_e|). For each e>1, partition the exponent list (1,2,\ldots,k-1) into consecutive intervals starting at the elements of J_e; the last ends at k−1. Then the full defect for (C_{2m}\rtimes C_{2^k}), relative to actual rational representations, consists of exactly:
1. B copies of (mathbb Z/2), from (M_G/R_G);
2. one copy of (mathbb Z/2^a) for each a=1,…,k (the pure 2-chain);
3. for each e>1, an initial factor list (mathbb Z/2^a), a=1,…,k−1, with the **largest exponent in each selected interval increased by one**.

For example, (C_{10}\rtimes C_8) has B=2 and type ((\mathbb Z/2)^3\oplus(\mathbb Z/4)^2\oplus(\mathbb Z/8)^2), of index 2¹³ and exponent eight. The scalar-to-character part alone has index 2⁹; the two odd-kernel Schur bits appear in each of the two central sectors.

## Why the Schur parity attaches to the largest exponent of each interval

Use edge-difference coordinates for the inside divisor grid of (C_m\times C_{2^{k-1}}), and keep the outside-mark edge. In each odd-mark chain d|m, write ℓ for the order exponent of the 2-primary mark and a=k−ℓ for the normalized edge exponent, 1≤a≤k−1. The edge at d=1 is divisible by (2^{a+1}), whereas each d>1 edge is divisible by (2^a). The outside-mark edge gives the remaining exponent one in the pure list. Odd-order root values are unrestricted locally at 2.

At fixed edge exponent a apply the rational cyclic character transform of (C_m) to the vector of edge values divided by (2^a). This transform is unimodular over Z₂ since m is odd. In all nontrivial conductors the input from d=1 drops out modulo 2 because that input was even. The square submatrix from the nonidentity mark coordinates to the nontrivial conductor coordinates is still unimodular: its complementary cofactor in the full transform is the identity-mark value of the trivial character, equal to one, times a unit determinant. Thus we may independently change the nonidentity normalized coordinates to nontrivial-conductor coordinates at each fixed exponent a. As all these coordinates have identical integral weight (2^a), this is an ambient unimodular change as well.

The normalized edge at exponent a of a cyclic 2-chain has character coefficient difference (-n_a+n_{a+1}), taking (n_k=0). This follows from the two adjacent jumps of a primitive conductor row. In the product inside subgroup these are Schur-orbit multiplicities for the nonlinear representations of G: restriction of the induced orbit sum is exactly the primitive character row of conductor (e2^j). Thus, on each new e-chain, the parity of the actual coefficient (n_j) is the sum of the normalized bits at a≥j. Subtract consecutive constrained tail sums to obtain one disjoint parity constraint per interval in the recipe.

Finally, on an interval with weights (2^a), an even sum of normalized coordinates adds one digit to the *largest* exponent, not the smallest. If b is its largest exponent, generators are (2^a e_a-2^b e_b) for a<b in the interval and (2^{b+1}e_b); integral ambient row operations subtract the multiples (2^{b-a}) and diagonalize. Add the independent (M_G/R_G) component supplied by the central binary product formula. This proves the full Smith type. All comparisons remain in the scalar integral model, separate from arithmetic projective and height claims.
