# A dyadic bank of extra endpoint reads has an exact conditional second moment

Continue [the first extra read](https://github.com/eliottcassidy2000/math/blob/9710f4f02a7034a4be2b6c94a7019cdbd5c35b3f/research/euler-gilbreath-first-extra-dyadic-read.md). There are 2M independent pools, all with mean t except pool zero with mean a. The M existing nonapex reads invert to named pair products V_j=Z_j Z_(M+j). Add r extra reads, where r divides M and r is a power of two, and write s=M/r. Conditional on V, the extra bank in suitable coordinates is a product of r independent signs W_l. Each W_l multiplies the first signs of the s pairs with j≡l mod r.

The added Pascal rows of local orders M−r through M−1 span exactly the r repeating lane masks: the high polynomial (1+x)^(M−r) equals 1+x^r+…+x^(M−r), and the remaining r low Pascal rows are invertible. The products therefore use disjoint groups of independent pairs. Their conditional means are products of the named pair-conditional means.

Put b=2t²/(1+t²) and b₀=(a²+t²−2a²t²)/(1−a²t²), taking degenerate endpoints by continuity. If P is the joint law of the old and new banks and Q keeps the old bank but takes the new bank uniformly and independently, then exactly

    1 + χ²(P || Q) = (1+b₀ b^(s−1))(1+b^s)^(r−1).

For an ordinary pair, E[(E[Z_j|V_j])²]=b. The corresponding marked value is b₀: the two conditional means are (a±t)/(1±at), with probabilities (1±at)/2. Given V, the likelihood ratio of the new bank is ∏_l(1+W_l E[W_l|V]). Its uniform second moment multiplies 1+E[W_l|V]² across lanes. Taking expectation over V factors again because the groups use disjoint pairs. This proves the identity, including the distinct marked factor.

Consequently replacing all r new bits by independent fair bits costs at most one half of the square root of the displayed product minus one. Also it costs exactly zero on any old-bank outcome for which every group contains a disagreeing ordinary pair. Thus both the typical conditional bias and the rare contexts can be priced before forgetting the pairing. At fixed nonzero interior bias parameter β, with a=(e/β)t as in the endpoint model, the replacement cost vanishes whenever r b^s→0 (the marked factor has b₀=O_β(b)). This is an upper bound criterion, not a claim of an exact TV cutoff for all partial banks or actual primes.
