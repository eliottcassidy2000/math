# Adding diagonals to the square: powerful-part tails for cliques

Fix h>=3 distinct integer offsets, and let Z_i be their individual B₂ parts. The natural density that every pair has Z_i Z_j>=T obeys

    d_h(T) ~ [2(h−1)/(h−2)] H_h T^(−h/4),
    H_h = ∏_p (1−1/p)^h E[p^(Σ_i E_i(p)/2)].

Here E_i is the local exponent contributed by the square-powerful part at offset i. Among hits, with y_i=log(Z_i/sqrt(T)), the limiting density is proportional to exp(−Σy_i/2) on y_i+y_j>=0. Precisely:
- With probability (h−2)/(2(h−1)), all y_i are nonnegative and independent exponentials of rate 1/2.
- Otherwise exactly one y_i is negative, at a uniformly chosen site. Its absolute value V is exponential of rate (h−2)/2; each other y_j=V+E_j', with the E_j' independent exponentials of rate 1/2, independent of V.

For four sites, this gives an exact progression with the same H_4. The [bare square](https://github.com/eliottcassidy2000/math/blob/06861abd8e847a47d62578bc2bd24b07ad5b87e5/research/riemann-powerful-parts-even-cycle-flat-mode.md) has density asymptotic to H_4 T^(-1) log T. One added diagonal halves that constant and preserves the logarithm: in the bare square the two ends of a diagonal have equal limiting log share u, with u uniform, and their sum is at least one with probability 1/2. With both diagonals the alternating direction is pinned and the answer becomes 3 H_4 T^(-1), with no log. In this last case, exactly one site lies below sqrt(T) in 2/3 of the limiting hits.

## Proof of the clique constant and limit

Extract one square carrier at each named site from the CRT law just as for the square. Its signed correction has finite absolute norm weighted by sqrt(∏r_i), with moment H_h. For any fixed shifts r_i, center the log coordinates at an equal share (log T)/2. On compact y boxes the shifted carrier converges, after multiplication by T^(h/4), to the measure with density 2^(-h) sqrt(∏r_i) exp(−Σy_i/2); this is direct summation of a^-2 over each interval of integers for the site r_i a². The constraint boundary has Lebesgue measure zero. The carrier tails outside compact y boxes are dominated uniformly by the same exponential measure on the enlarged cone y_i+y_j>=−2: partition into unit log boxes and bound each bin by its corresponding weighted integral times a fixed constant, shifting lower constraint endpoints by at most two. Translation of all y_i by one reduces this enlarged cone to the original one, whose integral is finite by the calculation below. Thus compact convergence extends to probability and bounded continuous tests, and the uniform bound times sqrt(∏r_i) permits summation over the correction.

For the integral on the cone at most one y_i is negative. Over the positive orthant the integral is 2^h before the carrier factor 2^(-h). In each negative-site sector put y_i=−v and y_j=v+u_j for j≠i. The Jacobian is 1 and the integrand separates as exp(−(h−2)v/2) times exp(−Σu_j/2). Its integral is 2^h/(h−2). Adding all h sectors gives the constant and the described mixture. This is a fixed-pattern natural-density result, not a bound on maxima.
