# The two minimal base-three carry ties separate when the base is varied

The [two shortest base-three classes](https://github.com/eliottcassidy2000/math/blob/0c5ae4c6395966b3b173c242db0d73b90dfa6c17/research/pascal-base-three-minimal-nonzero-ties.md) agree on length, centered sum, and unsigned digit inventory. Vary the transfer parameter q while holding their displayed centered digits fixed. Their trace polynomials are

    P₁(q) = 16 q⁵ (q−3)(q²−4q−48),
    P₂(q) = 16 q⁵ (q−3)(q−4)(q+12).

Thus their traces coincide at the base-three tie, but with different signed derivatives there: −816·3⁵ and −240·3⁵. They have no other common nonzero root. The second word has a formal tie at q=4; this is not a legal carry word in base 4 because its displayed integer centered digits must be half-integers in an even base.

## A seven-site replay of both polynomials

Use the representatives in the linked note, in their listed order. Repeatedly rotate the first zero to the middle of its triple and apply K(2a)K(0)K(2b)=qK(2(a+b)). Five contractions in each word reduce them to the seven-digit centered blocks

    (3,−1,2,1,3,1,−1),
    (3,−1,1,3,1,−1,2),

respectively, with the common scalar q⁵. In the cyclic matching formula, the coefficients of q^0, q^1, q^2, q^3 for the reduced blocks are respectively

    (2304, −576, −112, 16),
    (2304, −1152, 80, 16).

For a direct replay one can enumerate the 29 matchings of a seven-cycle (1,7,14,7 in sizes 0,1,2,3), multiplying 2x at each uncovered vertex and adding to the coefficient indexed by matching size. Factoring these cubics gives the stated polynomials. In particular the difference is 192 q⁶(3−q): the middle matching layers, not the full product or digit sum, distinguish the arrangements.

## Exact transfer to odd square multiples of base three

Let c be a positive odd integer and multiply every displayed centered digit by c while changing the base to Q. The conjugation by diag(c,1) gives

    K_Q(2cx) = c diag(c,1) K_(Q/c²)(2x) diag(c,1)^(-1).

Both words therefore give legal nonzero-sum ties of length 17 in every odd base Q=3c², with centered sum 8c; indeed c≤(Q−1)/2. These are bounded-length witnesses across an infinite family of bases, not a claim of shortest length there or a new prime-gap result. For odd integral Q at this common integer dilation, neither word has any other eligible base: the extra roots of P₁ are irrational or negative, and the extra positive root of P₂ would force even Q.
