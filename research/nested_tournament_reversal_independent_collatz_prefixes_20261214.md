# Independent Collatz prefixes in nested transitive-reversal tournaments

The [existing two-clock tower](https://github.com/eliottcassidy2000/math/commit/7846f0b71e2de450c983398645b81aae22960455) prescribes a shared Collatz word and then opposite next bits, using growing spectral delays. The two residues can in fact be prescribed **independently**, with no alternation or monotonicity constraint. No ordinal suffix is needed.

**Theorem.** At each stage prescribe any L≥1, two odd residues r,s modulo 2^L, and any positive odd m. There are induced-nested labeled towers, each consisting of a transitive core and the same fixed-contact newcomer, for which the two path counts read r,s respectively, and the first difference of the reciprocal characteristic polynomials is exactly in degree m+2. The cores are reverses of one another; the contact word is identical on the two sides. The L, m, and residue choices may vary arbitrarily between stages. Choosing each odd residue by the shortcut Collatz parity map prescribes two arbitrary finite odd-start words, independent of the exact spectral degree. This is not a claim about convergence or an arbitrary infinite parity word for a fixed integer.

## 1. The endpoints control the difference

Use the [transitive contact polynomial and path-count identity](https://github.com/eliottcassidy2000/math/commit/ab8620f77427970622e6f0c05aeeb870aaa6ba4a). For a word x of length n, P(q)=Σ_i(x_i−x_(n−1−i))q^i gives spectral difference z²P(1+z) and path difference H_+−H_−=P(0)−P(2).

Set M=2^L, and choose a nonzero binary polynomial A(q) of degree ≤L−1 with A(2)=(s−r)/2 mod 2^(L−1); use q^(L−1) for the zero residue. Take

    F(q) = q A(q) ∏_{j=0}^{m−2} (1−q^((L+1)2^j)).

The product is empty at m=1. Its signed blocks are disjoint, so coefficients are ternary. Put the positive bits of F at the left end of the contact word and the negative bits at the reflected right end; all other endpoint bits are zero. Leave disjoint support for the mirror copy and put only a palindrome in the interior. Then P=F−q^(n−1)F(q^−1), P(0)=0, and H_+−H_−≡−2A(2)≡r−s mod M.

For the exact order, F=(q−1)^(m−1)G with G having nonnegative coefficients and G(1)>0, because m−1 is even. The next coefficient of P, after extracting (q−1)^(m−1), is 2G'(1)−(n−m)G(1). If D=deg F, then G'/G at 1 is at most D−m+1, while disjoint supports give n−1>2D. The coefficient is therefore nonzero. The actual first spectral degree is m+2, including m=1.

## 2. Palindromic islands tune the common offset

Write W(x)=Σ_i x_i·2^(n−1−i) and let C_d count pairs of 1-bits at distance d. From the exact formula H(x)=1+N_10+Σ_{j<i} x_j(1−x_i)2^(i−j−1), eliminate the zeros to obtain

    H(x) = 1 + W(x) − x_last − 2 C_1 − Σ_{d≥2}2^(d−1) C_d.

Indeed N_10 equals number of runs of ones minus x_last, and the number of ones minus those runs is C_1. Here x_last=0 so H(x) is always odd. For residues modulo M, pairs at distance ≥L+1 have no effect, and interior bits at distance ≥L from the right endpoint do not affect W. Thus suitably separated palindromic islands can change H(x) modulo M without changing P.

Use an even total length and reserve two central adjacent slots. Setting these two initially zero slots to 11 changes H by −2 modulo M. For each h=2,…,L−1 reserve two mirror islands as zero placeholders. Setting two sites at distance h in each island changes H by −2^h modulo M. Use at least L+1 intervening zero sites between all reserved islands, the old copies and the two endpoint blocks, so that pair contributions do not interfere. Correct H to r modulo M sequentially from the lowest bit; H of the reverse is then s. The architecture is fixed before making these changes, so the positions of the endpoint bits and the characteristic vanishing order never move.

To nest, reserve the entire old contact word as a block of the left interior and its reverse as the mirror on the right. Select the left copy as the old vertices in both towers; their forward/reverse transitive orders and their contacts to the newcomer are unchanged. The copies add no antisymmetric coefficient at the new stage. This is why even reducing the chosen delay, or changing both requested prefixes, need not erase any old edge.

## Replay

A direct BigInt replay builds each core by (endpoint bits, separated old/auxiliary blocks, midpoint, reflected blocks, reflected endpoint bits). It computes H with a single running binary weight: for each zero add the current prefix weight and the 10 boundary bit, then update the weight by doubling and adding the next bit. Compute the first m+1 coefficients of P(1+z) by exact signed binomial sums. The following successive induced stages were verified, displaying (core order, first spectral degree, L, r, s, first word, second word):

    4260, 11, 7, 17, 91, 1010010, 1101110
    8618, 3, 5, 7, 7, 11101, 11101
    17736, 7, 8, 73, 103, 10111001, 11101111
    35486, 3, 1, 1, 1, 1, 1

The [atlas's degree-eleven census](https://github.com/eliottcassidy2000/abstract-structures/commit/bd1ff275e837b737892afe3e205ddc7d180288e3) gives much smaller witnesses for fixed spectral delay alone; this separate construction spends vertices on the endpoint and interior address spaces needed for arbitrary pairs of residues.
