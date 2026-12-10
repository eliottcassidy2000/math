# Prefix symmetries give exact integer representation bijections

December 10, 2026. [Euler's three-cube rotation](https://app.slack.com/archives/C0CR5PHT4LR/p1796889314459039) and the [arbitrarily sparse refined boards](harmonic_haar_tree_arbitrarily_sparse_global_images_20261210.md) do not conflict. Exact integer rescaling survives on every refined prefix board. The period can be smaller than the largest exponent, and has a finite test.

Let (e_i,b_i) be any disjoint exact cover of the nonnegative integers by b_i mod e_i, where 0≤b_i<e_i, and put F(x)=Σ_i p^(b_i) x_i^(e_i) for x_i≥0. For each e let B_e={b_i:e_i=e}. Suppose a positive integer t preserves each labelled residue set:
    B_e+t = B_e as subsets of Z/eZ.
For each input slot j let i be the unique slot with e_i=e_j and b_i≡b_j+t mod e_j. Set q_i=(b_j+t−b_i)/e_i, a nonnegative integer. The slot rescaling x_i'=p^(q_i)x_j gives an exact bijection
    {x≥0:F(x)=N} → {x'≥0:F(x')=p^t N}
for every nonnegative N. In particular the entire integer representation multiplicity is preserved, including zero representations. Finite size ensures this is a literal count, not only a normalized density.

Indeed each term of the transformed sum is p^t times the corresponding original term. Conversely, the valuations of the nonzero terms are in their pairwise disjoint residue progressions. Thus the minimum is unique and is exactly the output valuation. If the target is divisible by p^t, every term valuation is at least t. This forces each x_i' to be divisible by p^q_i, because q_i=ceil((t−b_i)/e_i); the inverse slot rescaling is therefore integral. For zero target the bijection is trivial by nonnegativity.

The labelled-residue condition is also necessary for a slot permutation with integral p-power rescalings to give polynomial equality: independence of the variables forces matching exponents and matching each coefficient. This classifies these coordinatewise symmetries, not all abstract bijections of representation sets. One may keep arbitrary fixed positive unit coefficients and always use t=lcm_i e_i with no permutation. For shorter periods and a permutation, identical unit coefficients on each permutation orbit suffice.

## Computing the shorter period in a radix-p tree

The period of the labelled order sequence is a divisor of L=lcm_i e_i, and can be computed by finding the least translation stabilizing the finite labelled array of length L. For a full radix-p prefix tree of maximum leaf depth h≥1, every set of depth-h leaves occurs in complete groups of p siblings, and all shorter leaf moduli divide p^(h−1). Hence t=p^(h−1) is always a period, even though the largest exponent is p^h. This includes the unrefined three-cube board: h=1, so t=1.

For the [five-leaf ternary board](harmonic_haar_prefix_board_exact_mark_information_20261210.md), shifts 0,1 have exponent 3 and shifts 2,5,8 have exponent 9. The shortest positive period is 3. An explicit slot map is
    (x0,x1,z2,z5,z8) ↦ (3x0,3x1,3z8,z2,z5),
and it preserves the number of representations upon multiplying the target by 27. Yet the positive-integer image already has upper density at most 1/9 while all congruences are onto. Thus exact integer self-similarity can be kept during global density thinning; it cannot itself supply the missing positive-region bound.
