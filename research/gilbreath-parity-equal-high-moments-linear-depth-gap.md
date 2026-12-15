# Equal high-order moments can hide a linear gap in optimal parity depth

[Cauchy's block-cycle example](https://github.com/eliottcassidy2000/math/blob/19b993d36597f08bcbb134e7a2257bc53e97da07/research/gilbreath-affine-peeling-all-ranks-equal-moment-gap.md) gives a one-query separation at every flat dimension while matching the acceptance moments. The gap need not remain one. The following family has exactly matched cardinalities and **all** parity moments through a level arbitrarily close to the dimension, and its optimal depths are known exactly.

Split the coordinates into one anchor z and t disjoint k-bit registers A₁,…,A_t, with t,k≥2 and n=1+tk. For j=1,…,t define the Boolean function
```
F_j(z,A)= z XOR 1[A₁=0] XOR ... XOR 1[A_j=0].
```

**Result.** All F_j are balanced with exactly 2^(n−1) accepts, have Boolean degree k, and have identical squarefree raw parity moments through order n−k−1=(t−1)k. Their exact adaptive parity depths are

    D_XOR(F_j) = 1 + j(k−1).

Thus the endpoint gap is (t−1)(k−1), already linear in n at fixed degree two, even though the matched moment order is then n−3.

## Moment matching

For each fixed register word, changing the anchor z toggles the result. The k-fold product of the complementary bits in an active block survives as its own top monomial, so degree is exactly k. The F₂ difference of any two members still has degree k or less. Multiplying by any squarefree monomial of degree ≤n−k−1 cannot create full support after multilinear reduction. Its sum over the cube is therefore zero. This proves equality of the named parity moments (not equality of the underlying rational or integer distributions beyond the cardinality).

## Exact adaptive depth

For each active register read its first k−1 bits. If any is nonzero its zero-test is finished; otherwise the term for that register is 1 plus its unread last bit. One final parity combines z with the surviving last bits, with the known constant added. This uses j(k−1)+1 reads.

For the reverse direction use the familiar [Fourier-granularity parity-tree bound](https://eccc.weizmann.ac.il/report/2018/174/): the unnormalized Walsh sum of a {0,1}-valued function computed at depth d is divisible by 2^(n−d). An accepting leaf is an affine space of dimension ≥n−d; summing a parity character there gives zero or its size up to sign. A sum over all accepting leaves preserves divisibility.

Choose the frequency that reads z and one bit from each active register, with no inactive frequencies. The sign function (−1)^F_j is a product of independent register signs. On one active register the sign is +1 everywhere except −1 at zero, so its unnormalized coefficient at a nonzero frequency is −2. Each inactive register contributes 2^k, and z contributes 2. As this frequency is nonzero, the indicator coefficient is −1/2 times the sign coefficient. Its valuation is exactly j+(t−j)k. Therefore depth ≥n−j−(t−j)k=1+j(k−1). No diagonalization or independent-probe assumption is used in the lower bound.

## Stronger: all variables essential and matched integer marginals

Replace z by the parity of r≥1 anchors and add the common linear form given by the parity of **all register bits** (not the anchors again). Now n=r+tk. Every variable is essential: inactive bits occur linearly, and each active bit's derivative is one plus the complementary product in the rest of that block, which is nonconstant for k≥2. Conditioning on any at most r−1 sites leaves at least one independent fair anchor, so every such named marginal among accepting assignments is *exactly uniform*, as an integer count, not just modulo two. This holds for each j on the same coordinates; the parity moments still agree through n−k−1 because the common linear terms cancel.

The depth 1+j(k−1) is unchanged: all common linear terms, including all anchors, can join the final query. On the lower side adding a linear form just translates the Fourier frequency of the sign function. Use the translated marked frequency; it is nonzero since all anchors are present, and its indicator coefficient has valuation r−1+j+(t−j)k. This gives the same lower bound. For k=2, take r=t: the examples on 3t individually essential variables match *integer* marginals through t−1 as well as parity moments through 3t−3, yet their exact depths differ by t−1.

## Sharp scale for all balanced quadratics

For degree-two balanced predicates the separation at k=2 is the largest possible. Over F₂ a quadratic's alternating **polar form** (not the acceptance moment matrix) has rank 2r. A linear coordinate change splits off r symplectic pairs; affine shifts absorb linear terms on these pairs. On the radical, the remaining linear term must be nonzero for balance: otherwise each symplectic-pair sign has nonzero bias and so does their product. Thus after an affine change the predicate is z XOR Σ_(i=1)^r u_i v_i up to a constant, with other coordinates unused. The same strategy and Walsh test give exact depth r+1. Since z is independent, r≤floor((n−1)/2), and degree exactly two implies r≥1. Among balanced degree-two predicates on n bits the maximal possible gap is consequently floor((n−1)/2)−1. The example attains it at odd n, and adding an unused bit attains it at even n, still matching every parity moment through order n−3. This sharpness assertion is about the balanced quadratic class.

The replay tests explicit algorithms, moments via the degree bound, and the exact nonzero Walsh coefficient in small instances. These are general marked Boolean comparisons, not assertions about functions actually produced by the prime-gap wall.

## Three archive comparisons

- [Mixed-power Fourier clocks](https://github.com/eliottcassidy2000/math/blob/8611bf71eae4be73313dfbc4eb4ab0f8bbed8476/05-knowledge/results/mixed_power_fourier_clocks_and_dyadic_square_exception_20261210.md): independent rails can be priced through a product of their Fourier responses; the marked frequency here uses every active block.
- [Walsh–odd-cycle factorization](https://github.com/eliottcassidy2000/math/blob/3d72ca09cf120fafa1a9e2ad58cc6727ef5e689e/01-canon/theorems/THM-076-walsh-ocf-factorization.md): a product law becomes informative only once the support is named. Here a single selected frequency certifies the exact adaptive lower bound.
- [Volume-balanced Paley shortcuts](https://github.com/eliottcassidy2000/math/blob/bc67c3cd3e658effe08f8df7128654f9a97de53d/05-knowledge/results/hardy_a000568_verified_frontier_20261211.md): equal bulk counts do not select the actual shortcut. The anchor equalizes acceptance size here without equalizing the cost of recovering the answer.
