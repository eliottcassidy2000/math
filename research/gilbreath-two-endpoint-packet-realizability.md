# Exactly which binary suffixes sustain a two-endpoint Gilbreath packet?

[Euler's corrected packet identity](https://app.slack.com/archives/C0CR5PHT4LR/p1797359496293659) shows that an unchanged-cutoff dyadic packet with both boundary impulses live can have joint Pascal charge two. The exact feasibility test below separates that algebraic saving from the supply of such packets. It is a conditional right-edge model using a prescribed incoming carry 1 on each step; it does not assume genuine prime gaps supply that carry.

Let a binary suffix of length L≥1 have polynomial B_0(z)=Σ_(j=0)^(L−1) b_j z^j in F₂[z], where j increases from the cutoff toward the old apex. At every step keep the cutoff fixed and inject carry 1 at its left edge. The new suffix grows by one: y_0=1, y_(j+1)=y_j+b_j. Write B_s for its polynomial after s steps. The terminal defect is live exactly when the old suffix has even weight, since y_(L+s)=1+B_s(1). The left defect is always live in this model.

**Exact criterion.** A run of T consecutive steps has both endpoint defects live iff

    B_0(z) = 1+z^(L−1)  mod (1+z)^T.

There are exactly 2^max(L−T,0) compatible initial suffixes. In particular, if T≥L the initial word is forced: for L≥2 its only ones are the two ends; for L=1 it is zero (the endpoints cancel in the polynomial). Every other initial word has a finite packet length, exactly the (1+z)-adic valuation of B_0(z)+1+z^(L−1), at most L−1. For a uniform random L-bit suffix, an independently prescribed T-step packet occurs with probability 2^(−min(T,L)); this is an exact count, not a distributional assertion for primes.

**Proof.** The template B_s*=1+z^(L+s−1) is carried to the next template by the same incoming 1, and every template has even weight. Let D_s=B_s+B_s*. The updates for the differences have incoming bit zero. Multiplying their next polynomial by 1+z gives the exact identity

    (1+z) D_(s+1) = z D_s + z^(L+s+1) D_s(1).

Therefore whenever the old suffix has even weight, D_s(1)=0 and the update divides D_s by one copy of 1+z, up to the unit z. If D_0 is divisible by (1+z)^T, this proves inductively that the first T old suffixes are even. Conversely, if they are all even, iterating the division identity gives (1+z)^T D_T=z^T D_0, so D_0 has the required divisibility. The vector space of polynomials of degree <L divisible by (1+z)^T has dimension max(L−T,0), giving the count.

There is also an adaptive form: only the initial polynomial's residue through order T at z=1 matters for these T even-weight tests. This is a repeated-prime seam rather than one unrelated parity read per age. The earlier [batch certificate](https://github.com/eliottcassidy2000/math/blob/a6748aa8ffa5317303a6027d7650f26e37d80da7/research/gilbreath-pascal-tail-batch-certificate.md) still needs a genuine initial suffix and supply of future bounded gaps; the unit-carry run condition is an extra hypothesis, not a consequence.
