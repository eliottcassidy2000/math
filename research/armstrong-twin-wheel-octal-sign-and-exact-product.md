# Armstrong twin wheel: octal sign, a uniform bias, and shift averaging

The [fixed-wheel carry law](https://github.com/eliottcassidy2000/math/blob/2cf44411449af958cff90f788c4e32eb4f07a43b/research/riemann-armstrong-carry-wheel-product-law.md) gives residue counts in the two-digit chart n=a²+(at+1)². Here is the exact comparison of the two twin orientations on *every* wheel containing 3. The split/inert distinction and the supplementary character of 2 are both needed: this is the same mod-8 dictionary that distinguishes the two signs in the project's [offset sieve and modular tables](https://app.slack.com/archives/C0CR5PHT4LR/p1797366197556419), not an identification of those arithmetic models.

Let S_p^+ and S_p^- count parameter residues (a,t) mod p with n and n+2, or n and n−2, surviving respectively. At p=2 they agree, and at p=3 they are 4 and 5. For p≥5, define M_p=p²−p. Then

    S_p^+/S_p^- = 1                                     (p=1 or 5 mod 8),
                = (M_p+1)/(M_p−1)                       (p=3 mod 8),
                = (M_p−1)/(M_p+1)                       (p=7 mod 8).

For split p, the characters of 2 and −2 agree, so the comparison is exact equality. For inert p, N_p(0)=0 and N_p(z)=p−χ(z) for z∈{2,−2}; there is no exceptional a=0 row at these two targets for p≥5. Thus S_p^+=M_p+χ(−2), S_p^-=M_p+χ(2). At 3, −2≡1, and the full carry row at 1 reverses the sign of the generic class-3 comparison.

For every finite wheel Q containing 3, all these counts are positive. Its ratio of surviving densities is the product of the displayed factors, with the factor 4/5 at 3. In particular **the minus orientation wins on every such wheel**, regardless of which compensating local primes are selected. Indeed
     
    log(product_(p≡3 mod 8, p≥11) (M_p+1)/(M_p−1))
      ≤ Σ_(k≥1) 2/(8k+2)^2
      ≤ 2(1/100+1/80) = 0.045.

Here p=8k+3, the summand dominates 2/(p²−p−1), and the last step is the integral comparison for a decreasing function. Dropping all the detrimental class-7 factors gives ratio at most (4/5)e^0.045 < 0.837. The infinite orientation ratio of the local singular products exists absolutely and is approximately **0.777185**. For a prime cutoff N the remaining absolute log error is at most 2/(N−1), by bounding each log with 2/(p−1)² and including all integers above N. At N=100,000 the interval from this elementary bound is [0.777169, 0.777201]. This concerns the *ratio* of local products, so no independent convergence of the unrenormalized individual survival densities is being claimed.

## A third shift averaged over one full wheel does not change that ratio

For fixed parameter residues (a,t) that pass the chosen twin test mod Q, exactly φ(Q) of the Q residues h allow n+h to pass the same wheel: translation by n permutes residues. Thus adding a third shift and averaging h over an entire residue period multiplies each twin density by φ(Q)/Q, with the same factor for either orientation. The result remains exact in every radial/radix rectangle if one averages over a full shift period without imposing an h-dependent geometric triangle cutoff. For a fixed wheel and a long interval of h instead, the relative correction is O(Q/H) by complete periods, before any end-of-range geometry is imposed. There is no implication for a fixed short shift, growing Q comparable to H, or actual prime triples.

This gives a definite signed bias in the wheel null model. It does **not** prove such a bias for actual twins or estimate the complementary signed prime correlation in the Hardy–Littlewood triangle problem.
