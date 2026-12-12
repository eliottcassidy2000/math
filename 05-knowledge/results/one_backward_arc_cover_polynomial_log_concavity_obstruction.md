# One backward arc makes the parity cover polynomial non-log-concave

[The first strong counterexamples](https://github.com/eliottcassidy2000/math/commit/8bc6576bfc8bb8dfc7a7a3da033adc175020cfd0) disprove real-rootedness of the parity-normalized odd-cycle cover polynomial but retain log-concavity. A one-backward-arc tournament disproves the latter in every order n≥17, in either parity.

Start with the transitive order on g+2 vertices and reverse only the first–last arc. This is strong, since that arc closes the ascending list into a spanning directed cycle. Every directed cycle uses the sole backward arc. An odd cycle of length 2j+1 chooses 2j−1 interior vertices, used in increasing order. No two cycles can be disjoint. In the [Rédei–Berge expansion](https://www.cip.ifi.lmu.de/~grinberg/algebra/redeiberge.pdf) each such cycle has weight two, so the cover polynomial is exactly
    P(q)=q^(g+2)+2 Σ_(j≥1) binom(g,2j−1) q^(g+2−2j).
The minimum exponent is one when n is odd and two when n is even, with no internal parity gaps. After removing the minimum monomial and writing the polynomial in q², the three coefficients from its highest degree are 1, 2g, 2 binom(g,3). Log-concavity at the middle requires
    4g²≥2 binom(g,3), equivalently g²−15g+2≤0.
It fails as soon as g≥15. For example n=17 gives the three top coefficients 1,30,910, and 30²<910. This family remains unimodal (the positive coefficients sample the odd binomial coefficients, and the leading 1 cannot break unimodality). Thus gaplessness, unimodality, log-concavity, and real-rootedness are genuinely different demands, even for an elementary strongly connected ladder. No assertion is made about the smallest possible counterexample or about covering all odd Hamilton counts.
