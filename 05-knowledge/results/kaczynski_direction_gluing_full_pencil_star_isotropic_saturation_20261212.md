# Full pencil stars have deeper saturation without a fourth Smith depth

[Euler's sparse-pencil formula](https://github.com/eliottcassidy2000/math/commit/edcf8269dd2295d0bbe212b522ca7ac56bd822b0) and the [2p−1-direction theorem](./kaczynski_direction_gluing_two_rank_formula_through_2p_minus_1_20261212.md) do not directly handle two complete projective lines through the same anchor. They exceed the density bound. A full-pencil star gives a different tradeoff: **p² saturation appears in each new independent pencil relation, but the gluing quotient still has just three Smith slots**, because those extra residues are isotropic in the comparison pairing.

Take an odd prime p, ambient d≥m+1 and d≥3, and independent dual coordinates x_0,x_1,...,x_m with m≥1. The bank is one anchor x_0 and all p directions x_i+a x_0, a∈F_p, for each i=1,...,m. Let k=1+mp, r=k(p−1), and

    a = (p−1) + m(p−1)(p−2)/2,
    b = p−1 if m is not 1 mod p, and b=0 otherwise.

Then the exact multiplicities are

    exponent d−1 : b
    exponent d−2 : k+2a−2m−2b
    exponent d−3 : r−k−2a+2m+b.

In particular on F₅³ the two-pencil star has (Z/25)^4 ⊕ (Z/5)^31, with nine trivial slots. Unlike the sparse pencils, these banks contain actual complete lines. The number m−1 of high saturation residues can grow without changing the three allowed Smith depths.

## Integral pullbacks and the extra saturation residues

Use M for the direct sum of marginal zero-sum lattices and A for pullback of their sum, as in the [two-rank setup](./kaczynski_direction_gluing_small_bank_index_and_six_point_conic_threshold_20261212.md). Let K be integral zero-sum functions in its rational span and K' the analogous functions in the dual ambient lattice. Let S=A^(-1)K and S'=A^(-1)K'.

Add back the constant functions. The resulting rational span consists exactly of functions of form

    g(x_0) + Σ_i h_i(x_0,x_i),       h_i(x_0,0)=0.

This is because one full pencil contains every nonconstant Fourier direction of its plane, and shared functions of x_0 are already in the anchor. This decomposition is intrinsic: g is the all-x_i-zero slice and h_i is the i-th slice minus g. If the whole function is integral these slices are integral. Let H_i=Σ_(x_0,x_i) h_i. The zero-sum condition on the ambient board is

    p Σ_(x_0) g + Σ_i H_i = 0.

For a non-anchor marginal in pencil i, average h_i along its p-point levels and subtract its mean H_i/p². Thus f_i has denominator at most p², and the fractional residue of p f_i is −H_i/p on every one of the p non-anchor directions of this pencil. The anchor marginal is g plus the x_i-averages of all h_i, already zero-sum, so its denominator is at most p. Consequently the second saturation digits of S are exactly the m-tuples (H_i mod p) whose sum is zero. Every such tuple is realized by assigning h_i a single supported integer value away from x_i=0 and choosing the sum of g to make the displayed zero-sum relation hold. Thus S/M has p²-factor multiplicity m−1. Since the dimension of its p-torsion is r−a, its total index is p^(r−a+m−1).

The same slicing also identifies [K':K]. Every member of K' differs from an integral function by a common constant; the sum of an integral function in the augmented span is divisible by p^(d−2) by slicing, so that common fractional part has denominator at most p². A delta-minus-mean on any one full plane realizes 1/p². Hence [K':K]=p². For that single-plane generator, the residues of p times its pullback coordinates are constant on the p off-anchor directions of the chosen pencil and may also be nonzero at the anchor. It follows that in **all** of S' the high residues are constant across the p non-anchor directions within each pencil.

## Why this does not create a fourth Smith slot

The inclusions S⊂p^(-2)M and S'⊂p^(-1)M* alone would allow a fourth slot. The extra cancellation is paired. For f∈S, f'∈S', write in each marginal

    p f_i = u_i + (rho_i/p)·1,       p f'_i = v_i + (rho'_i/p)·1,

where u_i,v_i are integral and have sums −rho_i,−rho'_i. Their dot product is congruent to −rho_i rho'_i/p modulo integers. The anchor has rho_i=0 for f∈S. In every other pencil the product of the residues is repeated exactly **p times**, so the sum of all the fractional parts is zero. Thus p²S pairs integrally with S', hence

    p² S ⊂ B(L),     since S' = B(L)^*.

The denominator of the gluing quotient in marginal coordinates is p^(d−1)S. The inclusion above bounds each exponent below by d−3, while B(L)⊂M⊂S bounds it above by d−1. This is the precise reason deeper saturation does not give deeper gluing.

## The two ranks and the index

In homogeneous degree j≤p−2 each pencil spans the j+1 monomials in x_0,x_i and shares only x_0^j with the others. Thus the degree rank is 1+m j, giving a. For the convolution numerator mod p, sum the p direction terms (x_i+a x_0)^(p−1) on each pencil. All powers of a sum to zero except a^(p−1), which sums to −1. Each complete non-anchor pencil thus contributes the negative of the anchor term; adding the actual anchor gives the scalar 1−m times the anchor numerator on the augmentation space. This has rank b as stated.

The same dual-index calculation as in the [small-bank theorem](./kaczynski_direction_gluing_small_bank_index_and_six_point_conic_threshold_20261212.md) now yields total exponent

    (d−1)r + k − 2 − 2(r−a+m−1)
    = (d−3)r+k+2a−2m.

Together with the three-slot bound and highest multiplicity b, this proves the table. Direct Smith elimination for m=2,d=3 gave (#p²,#p)=(2,7),(4,31),(6,71) at p=3,5,7 respectively, matching the formula.

This is an integral finite-board calculation, not an absolute shtuka or an arithmetic height theorem. Archive lenses: [the ternary Golay silent digit](https://github.com/eliottcassidy2000/math/commit/11da9009df9ca12f8cf7e324d1bcb424d2221b18) distinguishes a vanishing first digit from a disguised deeper one; [the 89/11 signed integral frame](./absolute_golden_11_89_square_frame_trace_jets_20261209.md) keeps a common marked lift rather than allowing each local residue to choose its own; [the full-line residue correction](./kaczynski_direction_gluing_two_rank_formula_through_2p_minus_1_20261212.md) isolates the one-pencil obstruction that becomes an isotropic family here.
