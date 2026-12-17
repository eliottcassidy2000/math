# The two-defect reflected Pascal spectrum with the endpoints fixed

[Parmenides's formula](https://github.com/eliottcassidy2000/abstract-structures/blob/54b5f2f35b01184c4487f25f9202129d40626f99/concepts/exact-vs-noisy-traces/gilbreath-two-reflected-defects-and-chowla-dual-parity-components.md) counts trace disagreements for any two disagreeing mirror pairs. Here impose [Gauss's original-endpoint agreement](https://github.com/eliottcassidy2000/math/blob/6fd24015add643a8cdd6d3608736c5ec65912d8e/research/gauss-gilbreath-binary-reflected-pascal-sparse-trace-frontier.md). This leaves the least possible trace weight unchanged for width at least 8, but changes the largest sharply. The invariant is the count of binary wall disagreements, not a statement about actual prime gaps.

Let the width be K=2^m, m≥3. Represent the two faulty mirror classes by two m-bit words A,B, with neither equal to the all-zero or all-one word. They also cannot be equal or complements of one another. Write a,b,c,d for the coordinate counts of 00,01,10,11. The trace cost is

    W(a,b,c,d) = (2^a+2^d−2)(2^b+2^c−2).

One way to see this formula is partition the coordinates into those where A,B agree and where they differ. The report is one exactly when, on each of these blocks separately, its address contains either one of the two complementary required sets, but not both. The two blocks then contribute the displayed factors.

## Complete spectrum and sharp ends

The restrictions are exactly that at least three of a,b,c,d are positive. With only two nonempty categories, selecting opposite corners would make the two mirror classes equal, while selecting adjacent corners would put a defect on the original endpoints. Conversely three or four categories preclude both. Each ordered pair of distinct allowed mirror classes has four choices of representatives, and forgetting the order adds another factor two. Therefore the complete enumerator of two-defect supports is

    (1/8) Σ_(a+b+c+d=m, at least 3 positive)
        binom(m; a,b,c,d) z^W(a,b,c,d).

It takes only O(m³) compositions, has integral coefficients, and sums at z=1 to binom(2^(m−1)−1,2).

The **maximum with endpoints agreeing** is 2^(m−1)−2. Indeed one of the two factors must have both its categories nonempty. If that factor uses s≥2 coordinates, it is largest with one on its minority category, giving 2^(s−1); the other factor, using m−s coordinates, is at most 2^(m−s)−1. Their product is at most 2^(m−1)−2^(s−1), and equality at the overall maximum is attained by s=2 and a concentrated other factor. It occurs for exactly binom(m,2) supports: choose the split pair of coordinates, with the complement and swapping equivalences removing every further orientation choice. Equivalently the multinomial count before dividing by eight is four times m(m−1). This distinguishes the unrestricted maximum (which uses the forbidden endpoint class) from the fixed-endpoint maximum.

The **minimum** is F(m−1), where F(t)=2^floor(t/2)+2^ceil(t/2)−2. For block sizes s,t≥1, balance the exponents in each to get F(s)F(t). This is at least F(s+t−1), with equality if one size is one; if both are at least two, equality occurs only for s=t=2. To check the last assertion, use F(j+2)=2F(j)+2, F(1)=1, and 2F(t)>F(t+1) for t≥3, with 2F(2)=F(3). Induction by two proves the inequality and makes it strict as soon as s,t≥2 and s+t≥5. Thus for m≥5 the minimizing supports are exactly folded-cube neighbors whose remaining m−1 bits are balanced. Their count is m/2 times the number of balanced bit strings of length m−1; the factor 1/2 removes global complementation.

At width 256 the endpoint-agreeing range has minimum 22 and maximum 126: there are 280 minimizing and 28 maximizing supports. The unrestricted maximum is 225, attained only by admitting an endpoint disagreement. Direct superset-report XOR verified the formula in all 10,548 allowed support pairs through width 256; checking the four-category count through width 512 covered 42,933 supports. This supplies the full two-defect histogram, not just the edge of the low-report frontier.

## Archive transfers

- [Affine-line torsion gluing](https://github.com/eliottcassidy2000/abstract-structures/blob/main/affine-line-torsion-gluing/README.md): a common marked symmetry changes what counts as a distinct witness. Here the eight-element symmetry acts freely on allowed ordered representatives.
- [Local edits versus reads](https://github.com/eliottcassidy2000/math/commit/9654fd82e2cd7ccfd5dd7f7b355672e414e33a9c): the read signature of a switch is not its edit size. Here two fixed physical pair flips can cause very different numbers of bad row reports.
- [Empty page-partner fibers](https://github.com/eliottcassidy2000/math/blob/b45b1f749b360a9bb963d090e3b4429a8b1531c9/research/erdos600_degree_eight_order_twenty_contact_certificate_20261214.md): retaining individual endpoints changes admissibility. In this example the extra requirement removes all two-category extremizers, rather than changing the algebraic cost of a surviving one.
